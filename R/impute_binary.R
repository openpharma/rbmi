#' Impute missing binary outcomes
#'
#' For binary outcomes, the strategies specify a latent normal distribution.
#' Imputation samples jointly conditional on all observed binary responses,
#' including those recorded on or after the ICE, and thresholds the sampled
#' latent values at zero to fill missing responses. Sampling requires
#' `TruncatedNormal` and uses the current R random stream.
#' Binary strategy updates that change which observations enter the fitted
#' model require a new call to [draws()].
#'
#' @rdname impute
#' @export
impute.draws_binary <- function(
    draws,
    references = NULL,
    update_strategy = NULL,
    strategies = getStrategies()
) {
    validate(draws)
    data <- draws$data$clone(deep = TRUE)
    if (!is.null(update_strategy)) {
        update_strategy <- as_dataframe(update_strategy)
        validate_dataice(data$data, update_strategy, data$vars, update = TRUE)
        ids <- as.character(update_strategy[[data$vars$subjid]])
        was_mar <- unlist(data$strategies[ids], use.names = FALSE) == "MAR"
        is_mar <- update_strategy[[data$vars$strategy]] == "MAR"
        if (
            any(
                unlist(data$strategy_lock[ids], use.names = FALSE) &
                    (was_mar != is_mar)
            )
        ) {
            stop(
                "Refit with the updated ICE strategies to change which binary responses enter the model.",
                call. = FALSE
            )
        }
        data$update_strategies(update_strategy)
    }
    assert_that(
        identical(binary_fit_mask(data), draws$binary_design$fit_mask),
        msg = "Refit with the updated ICE strategies to change which binary responses enter the model."
    )
    validate_strategies(strategies, data$strategies)
    references <- resolve_visit_references(data, references)
    assert_that(
        all(levels(data$data[[data$vars$group]]) %in% names(references)),
        msg = "`references` must provide a mapping for every treatment group."
    )
    if (
        any(unlist(data$is_missing)) &&
            !requireNamespace("TruncatedNormal", quietly = TRUE)
    ) {
        stop(
            "Install the 'TruncatedNormal' package to impute missing binary outcomes.",
            call. = FALSE
        )
    }

    samples <- transpose_samples(draws$samples)
    patients <- lapply(names(samples$index), function(id) {
        index <- samples$index[[id]]
        patient <- data$extract_by_id(id)
        values <- if (any(patient$is_missing)) {
            impute_binary_subject(
                id,
                patient,
                index,
                samples,
                data$vars,
                draws$binary_design,
                references,
                strategies
            )
        } else {
            rep(list(integer()), length(index))
        }
        imputation_list_single(
            D = 1L,
            imputations = lapply(values, function(y) {
                imputation_single(id = id, values = y)
            })
        )
    })
    result <- as_imputation(
        imputations = convert_to_imputation_list_df(
            patients,
            lapply(draws$samples, `[[`, "ids")
        ),
        data = data,
        method = draws$method,
        references = references
    )
    class(result) <- c("imputation_binary", class(result))
    validate(result)
    result
}

#' Reconstruct predictors using the fitted binary model coding
#'
#' @param data Scheduled rows for the subject and treatment group of interest.
#' @param design Binary predictor specification retained by `prepare_mcmc_design()`.
#' @return A finite model matrix with the fitted columns in their original order.
#' @keywords internal
binary_design_matrix <- function(data, design) {
    frame <- stats::model.frame(
        design$terms,
        data,
        na.action = stats::na.fail,
        xlev = design$xlevels
    )
    X <- stats::model.matrix(
        design$terms,
        frame,
        contrasts.arg = design$contrasts
    )
    assert_that(
        identical(colnames(X), design$columns) && all(is.finite(X)),
        msg = "Binary imputation predictors must be finite and match the fitted design."
    )
    X
}

#' Impute one subject under the assigned binary ICE strategy
#'
#' @param id Subject identifier for error reporting.
#' @param patient Subject record returned by `extract_by_id()`.
#' @param index Posterior sample indices containing this subject.
#' @param samples Transposed posterior samples with coefficients and group correlations.
#' @param vars Variable specification from [set_vars()].
#' @param design Binary predictor specification retained by `prepare_mcmc_design()`.
#' @param references Named mapping from treatment groups to reference groups.
#' @param strategies Named list of strategy functions.
#' @return List indexed in draw order, each element containing the imputed binary
#'   values in scheduled missing-visit order.
#' @keywords internal
impute_binary_subject <- function(
    id,
    patient,
    index,
    samples,
    vars,
    design,
    references,
    strategies
) {
    group <- as.character(patient$group)
    strategy <- patient$strategy
    actual <- get_visit_distribution_parameters(
        binary_design_matrix(patient$data, design),
        samples$beta[index],
        samples$sigma[[group]][index]
    )
    strategy_fn <- strategies[[strategy]]
    built_in <- identical(strategy_fn, getStrategies()[[strategy]])
    if (built_in && (strategy == "MAR" || all(patient$is_mar))) {
        target <- actual
    } else {
        if (identical(strategy_fn, strategy_LMCF) && !any(patient$is_mar)) {
            stop(
                "Binary LMCF requires a scheduled pre-ICE visit for subject ",
                id,
                ".",
                call. = FALSE
            )
        }
        reference <- references[[group]]
        ref_data <- patient$data
        ref_data[[vars$group]] <- replace_factor_values(
            ref_data[[vars$group]],
            reference
        )
        ref <- get_visit_distribution_parameters(
            binary_design_matrix(ref_data, design),
            samples$beta[index],
            samples$sigma[[reference]][index]
        )
        target <- Map(
            function(a, r) strategy_fn(a, r, index_mar = patient$is_mar),
            actual,
            ref
        )
    }
    Map(
        function(pars, draw) {
            tryCatch(
                sample_binary_outcomes(patient$outcome, pars),
                error = function(e) {
                    stop(
                        sprintf(
                            paste(
                                "Binary sampling failed for subject %s, draw %d: %s.",
                                "The observed responses are nearly impossible under this draw's",
                                "latent correlation matrix (smallest eigenvalue %.1e).",
                                "Refit with `method_bayes(min_eigen = )`, for example 1e-3."
                            ),
                            id,
                            draw,
                            conditionMessage(e),
                            min(eigen(pars$sigma, TRUE, TRUE)$values)
                        ),
                        call. = FALSE
                    )
                }
            )
        },
        target,
        index
    )
}

#' Sample missing responses conditional on observed latent signs
#'
#' Draws the latent vector from its normal distribution truncated to the
#' observed signs (lower bound 0 for responses, upper bound 0 for
#' nonresponses, unbounded for missing visits) and returns the signs of the
#' missing visits.
#'
#' @param y Scheduled binary responses with NA at missing visits.
#' @param pars List with latent normal mean vector `mu` and covariance matrix `sigma`.
#' @param max_tries Number of rejection proposals, see [sample_truncated_mvnorm()].
#' @return Integer vector of sampled outcomes for the missing visits, in input order.
#' @keywords internal
sample_binary_outcomes <- function(y, pars, max_tries = 64L) {
    assert_that(
        (is.numeric(y) || is.logical(y) && all(is.na(y))) &&
            all(is.na(y) | y %in% c(0, 1)),
        length(y) == length(pars$mu),
        msg = "Binary outcomes must be 0, 1 or NA and match the latent mean."
    )
    if (!anyNA(y)) {
        return(integer())
    }
    lower <- ifelse(!is.na(y) & y == 1, 0, -Inf)
    upper <- ifelse(!is.na(y) & y == 0, 0, Inf)
    latent <- sample_truncated_mvnorm(
        pars$mu,
        pars$sigma,
        lower,
        upper,
        max_tries
    )
    as.integer(latent[is.na(y)] > 0)
}

#' Draw one vector from a truncated multivariate normal distribution
#'
#' A faster drop-in for `TruncatedNormal::rtmvnorm(1, mu, sigma, lb, ub)` when
#' some coordinates are unbounded. The bounded coordinates are drawn from their
#' truncated marginal distribution, first by rejection from up to `max_tries`
#' normal proposals and otherwise with [TruncatedNormal::rtmvnorm()]. The
#' unbounded coordinates are then drawn from their normal distribution
#' conditional on the bounded ones. Both routes give exact draws.
#'
#' @param mu Mean vector.
#' @param sigma Covariance matrix.
#' @param lower Lower bounds; `-Inf` for none.
#' @param upper Upper bounds; `Inf` for none.
#' @param max_tries Number of rejection proposals before the fallback.
#' @return Numeric vector of length `length(mu)` within the bounds.
#' @keywords internal
sample_truncated_mvnorm <- function(mu, sigma, lower, upper, max_tries = 64L) {
    n <- length(mu)
    if (missing(lower)) {
        lower <- rep(-Inf, n)
    }
    if (missing(upper)) {
        upper <- rep(Inf, n)
    }
    assert_that(
        is.numeric(mu) && n > 0L && all(is.finite(mu)),
        is.matrix(sigma) &&
            is.numeric(sigma) &&
            identical(dim(sigma), c(n, n)) &&
            all(is.finite(sigma)),
        is.numeric(lower) &&
            is.numeric(upper) &&
            length(lower) == n &&
            length(upper) == n &&
            !anyNA(lower) &&
            !anyNA(upper) &&
            all(lower < upper),
        msg = "Latent means, covariance and bounds must have compatible dimensions and valid values."
    )
    assert_that(
        length(max_tries) == 1L &&
            is.numeric(max_tries) &&
            is.finite(max_tries) &&
            max_tries >= 0 &&
            max_tries == floor(max_tries),
        msg = "`max_tries` must be a non-negative integer."
    )
    sigma <- (sigma + t(sigma)) / 2
    bounded <- which(is.finite(lower) | is.finite(upper))
    free <- setdiff(seq_along(mu), bounded)
    if (!length(bounded)) {
        return(mu + drop(crossprod(chol(sigma), stats::rnorm(length(mu)))))
    }
    latent <- numeric(length(mu))
    sigma_bb <- sigma[bounded, bounded, drop = FALSE]
    R_bb <- chol(sigma_bb)
    latent_b <- sample_truncated_rejection(
        mu[bounded],
        R_bb,
        lower[bounded],
        upper[bounded],
        max_tries
    )
    if (is.null(latent_b)) {
        latent_b <- sample_truncated_rtmvnorm(
            mu[bounded],
            sigma_bb,
            lower[bounded],
            upper[bounded]
        )
    }
    latent[bounded] <- latent_b
    if (length(free)) {
        # Gaussian conditional of the free coordinates given the bounded ones.
        S_bf <- sigma[bounded, free, drop = FALSE]
        W <- backsolve(R_bb, forwardsolve(t(R_bb), S_bf))
        mu_c <- mu[free] + drop(crossprod(W, latent[bounded] - mu[bounded]))
        S_c <- sigma[free, free, drop = FALSE] - crossprod(S_bf, W)
        S_c <- (S_c + t(S_c)) / 2
        latent[free] <- mu_c +
            drop(crossprod(chol(S_c), stats::rnorm(length(free))))
    }
    latent
}

#' Draw a truncated normal vector by rejection
#'
#' @param mu Mean vector.
#' @param R Upper Cholesky factor of the covariance matrix.
#' @param lower Lower bounds.
#' @param upper Upper bounds.
#' @param max_tries Number of normal proposals.
#' @return The first proposal within the bounds, or `NULL` if none is.
#' @keywords internal
sample_truncated_rejection <- function(mu, R, lower, upper, max_tries) {
    k <- length(mu)
    z <- matrix(stats::rnorm(max_tries * k), max_tries, k)
    candidates <- z %*%
        R +
        rep(mu, each = max_tries)
    inside <- candidates >= rep(lower, each = max_tries) &
        candidates <= rep(upper, each = max_tries)
    accepted <- which(rowSums(inside) == k)
    if (length(accepted)) candidates[accepted[1L], ] else NULL
}

#' Draw a truncated normal vector with `TruncatedNormal`
#'
#' @param mu Mean vector.
#' @param sigma Covariance matrix.
#' @param lower Lower bounds.
#' @param upper Upper bounds.
#'
#' @return Numeric vector within the bounds. Warnings from
#'   [TruncatedNormal::rtmvnorm()] are raised as errors.
#' @keywords internal
sample_truncated_rtmvnorm <- function(mu, sigma, lower, upper) {
    latent <- withCallingHandlers(
        as.numeric(TruncatedNormal::rtmvnorm(
            1L,
            mu = mu,
            sigma = sigma,
            lb = lower,
            ub = upper
        )),
        warning = function(w) stop(conditionMessage(w), call. = FALSE)
    )
    assert_that(
        length(latent) == length(mu) &&
            all(is.finite(latent) & latent >= lower & latent <= upper),
        msg = "Invalid latent draw from the truncated normal distribution."
    )
    latent
}
