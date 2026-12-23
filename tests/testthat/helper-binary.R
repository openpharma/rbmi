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

#' Exact probabilities of the missing response patterns given the observed ones
#'
#' @param y Binary responses with NA at missing visits.
#' @param mu Latent normal mean vector.
#' @param sigma Latent covariance matrix.
#' @return Named vector of conditional probabilities of each 0/1 pattern of the
#'   missing visits, named by the pattern (e.g. `"01"`), from orthant
#'   probabilities computed with `mvtnorm::pmvnorm()`.
#' @noRd
binary_pattern_probabilities <- function(y, mu, sigma) {
    missing <- which(is.na(y))
    patterns <- as.matrix(expand.grid(rep(list(0:1), length(missing))))
    joint <- apply(patterns, 1, function(pattern) {
        v <- y
        v[missing] <- pattern
        mvtnorm::pmvnorm(
            lower = ifelse(v == 1, 0, -Inf),
            upper = ifelse(v == 1, Inf, 0),
            mean = mu,
            sigma = sigma,
            algorithm = mvtnorm::Miwa()
        )[[1]]
    })
    stats::setNames(
        joint / sum(joint),
        apply(patterns, 1, paste, collapse = "")
    )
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
