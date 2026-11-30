#' Build a balanced two-arm binary test fixture
#'
#' @return Scheduled data frame for eight subjects at two visits.
#' @noRd
binary_trial <- function() {
    dat <- expand.grid(
        subjid = factor(letters[1:8]),
        visit = factor(c("early", "late"), levels = c("early", "late"))
    )
    dat$group <- factor(rep(rep(c("active", "control"), each = 4), 2))
    dat$outcome <- rep(0:1, 8)
    dat$status <- as.integer(dat$visit == "late" & dat$subjid == "a")
    dat
}

#' Construct deterministic posterior samples for imputation tests
#'
#' @param dat Scheduled trial data.
#' @param ice Optional ICE records.
#' @param vars Variable specification.
#' @param n Number of identical samples.
#' @param beta Fixed coefficients, defaulting to zero.
#' @param sigma Named group correlation matrices, defaulting to identity matrices.
#' @return Binary draws object with the fitted design specification.
#' @noRd
fixed_binary_draws <- function(
    dat,
    ice = NULL,
    vars = set_vars(),
    n = 3L,
    beta = NULL,
    sigma = NULL
) {
    prepared <- prepare_binary_trial(dat, ice, vars)
    data <- prepared$data
    if (is.null(beta)) {
        beta <- numeric(ncol(prepared$design))
    }
    if (is.null(sigma)) {
        groups <- levels(dat[[vars$group]])
        sigma <- setNames(
            rep(list(diag(length(data$visits))), length(groups)),
            groups
        )
    }
    sample <- sample_single(
        ids = data$ids,
        beta = beta,
        sigma = sigma,
        failed = FALSE
    )
    design <- prepared[c("terms", "contrasts", "xlevels", "fit_mask")]
    design$columns <- colnames(prepared$design)
    as_draws(
        method_bayes(n_samples = n),
        sample_list(rep(list(sample), n)),
        data,
        data$formula,
        outcome = "binary",
        binary_design = design
    )
}


#' Prepare scheduled binary test data for model assertions
#'
#' @param data Scheduled trial data.
#' @param data_ice ICE records or NULL.
#' @param vars Variable specification.
#' @return List with the longitudinal data object, design matrix and predictor metadata.
#' @noRd
prepare_binary_trial <- function(data, data_ice, vars) {
    longdata <- longDataConstructor$new(data, vars)
    longdata$set_strategies(data_ice)
    model <- prepare_mcmc_design(longdata, "binary")
    c(list(data = longdata, design = model$design), model$binary_design)
}
