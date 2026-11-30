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
        if (any(unlist(data$strategy_lock[ids], use.names = FALSE) & (was_mar != is_mar))) {
            stop("Refit with the updated ICE strategies to change which binary responses enter the model.",
                call. = FALSE)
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
    if (any(unlist(data$is_missing)) && !requireNamespace("TruncatedNormal", quietly = TRUE)) {
        stop("Install the 'TruncatedNormal' package to impute missing binary outcomes.", call. = FALSE)
    }

    samples <- transpose_samples(draws$samples)
    patients <- lapply(names(samples$index), function(id) {
        index <- samples$index[[id]]
        patient <- data$extract_by_id(id)
        values <- if (any(patient$is_missing)) {
            impute_binary_subject(id, patient, index, samples, data$vars,
                draws$binary_design, references, strategies)
        } else {
            rep(list(integer()), length(index))
        }
        imputation_list_single(D = 1L, imputations = lapply(values, function(y) {
            imputation_single(id = id, values = y)
        }))
    })
    result <- as_imputation(
        imputations = convert_to_imputation_list_df(patients, lapply(draws$samples, `[[`, "ids")),
        data = data, method = draws$method, references = references
    )
    class(result) <- c("imputation_binary", class(result))
    validate(result)
    result
}

binary_design_matrix <- function(data, design) {
    frame <- stats::model.frame(design$terms, data, na.action = stats::na.fail,
        xlev = design$xlevels)
    X <- stats::model.matrix(design$terms, frame, contrasts.arg = design$contrasts)
    assert_that(
        identical(colnames(X), design$columns) && all(is.finite(X)),
        msg = "Binary imputation predictors must be finite and match the fitted design."
    )
    X
}

impute_binary_subject <- function(id, patient, index, samples, vars, design, references, strategies) {
    group <- as.character(patient$group)
    strategy <- patient$strategy
    actual <- get_visit_distribution_parameters(
        binary_design_matrix(patient$data, design), samples$beta[index], samples$sigma[[group]][index]
    )
    if ((strategy == "MAR" && identical(strategies[[strategy]], strategy_MAR)) ||
        (strategy != "MAR" && all(patient$is_mar))) {
        target <- actual
    } else {
        if (strategy == "LMCF" && !any(patient$is_mar)) {
            stop("Binary LMCF requires a scheduled pre-ICE visit for subject ", id, ".", call. = FALSE)
        }
        reference <- references[[group]]
        ref_data <- patient$data
        ref_data[[vars$group]] <- replace_factor_values(ref_data[[vars$group]], reference)
        ref <- get_visit_distribution_parameters(
            binary_design_matrix(ref_data, design), samples$beta[index], samples$sigma[[reference]][index]
        )
        target <- Map(function(a, r) strategies[[strategy]](a, r, patient$is_mar), actual, ref)
    }
    Map(function(pars, draw) {
        tryCatch(
            sample_binary_outcomes(patient$outcome, pars),
            error = function(e) stop(sprintf(
                "Binary sampling failed for subject %s, draw %d: %s", id, draw, conditionMessage(e)
            ), call. = FALSE)
        )
    }, target, index)
}

sample_binary_outcomes <- function(y, pars) {
    lower <- rep(-Inf, length(y))
    upper <- rep(Inf, length(y))
    lower[which(y == 1)] <- 0
    upper[which(y == 0)] <- 0
    sigma <- (pars$sigma + t(pars$sigma)) / 2
    latent <- withCallingHandlers(
        as.numeric(TruncatedNormal::rtmvnorm(1L, mu = pars$mu, sigma = sigma, lb = lower, ub = upper)),
        warning = function(w) stop(conditionMessage(w), call. = FALSE)
    )
    assert_that(
        length(latent) == length(y) && all(is.finite(latent) & latent >= lower & latent <= upper),
        msg = "Invalid latent draw from the truncated normal distribution."
    )
    as.integer(latent[is.na(y)] > 0)
}
