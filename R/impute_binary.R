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
    callback <- strategies[[strategy]]
    built_in <- identical(callback, getStrategies()[[strategy]])
    if (built_in && (strategy == "MAR" || all(patient$is_mar))) {
        target <- actual
    } else {
        if (identical(callback, strategy_LMCF) && !any(patient$is_mar)) {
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
            function(a, r) callback(a, r, index_mar = patient$is_mar),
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
                            "Binary sampling failed for subject %s, draw %d: %s",
                            id,
                            draw,
                            conditionMessage(e)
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
#' @param y Scheduled binary responses with NA at missing visits.
#' @param pars List with latent normal mean vector `mu` and covariance matrix `sigma`.
#' @return Integer vector of sampled outcomes for the missing visits, in input order.
#' @keywords internal
sample_binary_outcomes <- function(y, pars) {
    lower <- rep(-Inf, length(y))
    upper <- rep(Inf, length(y))
    lower[which(y == 1)] <- 0
    upper[which(y == 0)] <- 0
    sigma <- (pars$sigma + t(pars$sigma)) / 2
    latent <- withCallingHandlers(
        as.numeric(TruncatedNormal::rtmvnorm(
            1L,
            mu = pars$mu,
            sigma = sigma,
            lb = lower,
            ub = upper
        )),
        warning = function(w) stop(conditionMessage(w), call. = FALSE)
    )
    assert_that(
        length(latent) == length(y) &&
            all(is.finite(latent) & latent >= lower & latent <= upper),
        msg = "Invalid latent draw from the truncated normal distribution."
    )
    as.integer(latent[is.na(y)] > 0)
}
