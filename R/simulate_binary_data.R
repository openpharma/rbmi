#' Simulate longitudinal binary data
#'
#' Simulate a two-arm trial with correlated binary outcomes, intercurrent
#' events (ICEs), and missing outcomes. [simulate_data()] generates the latent
#' Gaussian trajectories and applies the post-ICE1 strategy and missingness
#' rules. The binary response is 1 if the latent outcome is greater than zero
#' and 0 otherwise.
#'
#' @param pars_c,pars_t A `simul_pars` object from [set_simul_pars()] for the
#'   control or intervention arm. Supply finite latent means and a symmetric,
#'   positive-definite covariance matrix for baseline and each follow-up visit.
#'   Both arms must have the same number of visits and at least one follow-up.
#' @inheritParams simulate_data
#'
#' @details
#' Each arm's covariance matrix is converted to a correlation matrix for
#' simulation. Supply `mu` on the unit-variance probit scale. To target response
#' probabilities `p` in the absence of ICEs, use `mu = qnorm(p)` with `p`
#' strictly between 0 and 1. For a randomized trial, use the same baseline
#' latent mean in both arms.
#'
#' The post-ICE1 strategy applies to the intervention arm on the latent scale.
#' `prob_ice1` is the probability of ICE1 after a visit for a subject whose
#' current latent outcome equals the arm's baseline latent mean.
#' `or_outcome_ice1` is the odds ratio for ICE1 per one-unit increase in the
#' current latent outcome, which has unit marginal variance in the absence of
#' ICEs. Set it to 1 for an outcome-independent ICE1 hazard.
#'
#' @return A `data.frame` with one row per subject and scheduled visit. It has
#'   the same columns as [simulate_data()]. The columns `outcome_bl`,
#'   `outcome_noICE`, and `outcome` contain integer binary responses. `outcome_bl`
#'   repeats the observed baseline response at each visit, `outcome_noICE`
#'   contains the complete response trajectory in the absence of ICEs, and
#'   `outcome` contains the observed trajectory with `NA` for missing responses.
#'
#' @seealso [set_simul_pars()], [simulate_data()], [simulate_count_data()]
#'
#' @examples
#' set.seed(195)
#' sigma <- 0.5^abs(outer(0:3, 0:3, "-"))
#' pars_c <- set_simul_pars(
#'     mu = qnorm(c(0.3, 0.4, 0.45, 0.5)),
#'     sigma = sigma,
#'     n = 50,
#'     prob_ice1 = 0.15,
#'     prob_post_ice1_dropout = 0.4
#' )
#' pars_t <- pars_c
#' pars_t$mu <- qnorm(c(0.3, 0.5, 0.6, 0.7))
#' data <- simulate_binary_data(pars_c, pars_t, post_ice1_traj = "CIR")
#' head(data)
#'
#' @export
simulate_binary_data <- function(
    pars_c,
    pars_t,
    post_ice1_traj,
    strategies = getStrategies()
) {
    as_latent_pars <- function(pars, arg) {
        assert_that(
            has_class(pars, "simul_pars"),
            msg = sprintf("`%s` must be of class `simul_pars`", arg)
        )
        assert_that(
            is.numeric(pars$mu),
            is.vector(pars$mu),
            length(pars$mu) >= 2L,
            all(is.finite(pars$mu)),
            msg = sprintf("`%s$mu` must contain finite means for baseline and at least one follow-up", arg)
        )
        assert_that(
            is.numeric(pars$n),
            length(pars$n) == 1L,
            is.finite(pars$n),
            pars$n > 0 && pars$n == trunc(pars$n),
            msg = sprintf("`%s$n` must be a positive integer", arg)
        )
        sigma_msg <- sprintf(
            "`%s$sigma` must be a finite, symmetric, positive-definite matrix with one row and column per visit",
            arg
        )
        sigma <- pars$sigma
        assert_that(
            is.numeric(sigma),
            is.matrix(sigma),
            all(dim(sigma) == length(pars$mu)),
            all(is.finite(sigma)),
            isSymmetric(unname(sigma)),
            all(diag(sigma) > 0),
            msg = sigma_msg
        )
        correlation <- stats::cov2cor(sigma)
        assert_that(
            all(is.finite(correlation)),
            !is.null(tryCatch(chol(correlation), error = function(e) NULL)),
            msg = sigma_msg
        )
        pars$sigma <- correlation
        pars
    }

    pars_c <- as_latent_pars(pars_c, "pars_c")
    pars_t <- as_latent_pars(pars_t, "pars_t")
    data <- simulate_data(pars_c, pars_t, post_ice1_traj, strategies)
    outcome_columns <- c("outcome_bl", "outcome_noICE", "outcome")
    data[outcome_columns] <- lapply(data[outcome_columns], function(z) as.integer(z > 0))
    data
}
