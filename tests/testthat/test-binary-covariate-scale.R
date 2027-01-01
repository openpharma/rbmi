test_that("binary posterior sampling is stable for a large-scale covariate", {
    skip_if_not(is_core_test())
    skip_if_not_installed("rstan")
    skip_if_not_installed("lpSolve")

    set.seed(1)
    n <- 60
    dat <- expand.grid(id = factor(seq_len(n)), visit = factor(c("v1", "v2")))
    dat$grp <- factor(ifelse(as.integer(dat$id) <= n / 2, "A", "B"))
    dat$x <- rnorm(n)[dat$id]
    dat$y <- rbinom(nrow(dat), 1, pnorm(-0.3 + 0.5 * dat$x))
    dat <- dat[order(dat$id, dat$visit), ]
    dat$y[sample(nrow(dat), 20)] <- NA

    vars <- set_vars(
        subjid = "id", visit = "visit", group = "grp", outcome = "y",
        covariates = "x"
    )
    # The flat coefficient prior gives the same posterior after changing units.
    method <- method_bayes(
        n_samples = 200,
        control = control_bayes(warmup = 500, seed = 2)
    )
    fit <- function(multiplier) {
        scaled <- transform(dat, x = x * multiplier)
        draws(scaled, NULL, vars, method, outcome = "binary", quiet = TRUE)
    }
    reference <- fit(1)
    large <- fit(1e5)
    column <- match("x", colnames(prepare_binary_trial(dat, NULL, vars)$design))
    slopes <- function(fit) {
        vapply(fit$samples, function(sample) sample$beta[column], numeric(1))
    }
    large_slopes <- slopes(large) * 1e5
    probs <- c(0.05, 0.5, 0.95)
    large_quantiles <- quantile(large_slopes, probs)
    reference_quantiles <- quantile(slopes(reference), probs)

    expect_length(large_slopes, 200)
    expect_gt(length(unique(large_slopes)), 150)
    expect_gt(large_quantiles[[1]], 0)
    # Allow Monte Carlo variation between the two fits.
    expect_lt(max(abs(large_quantiles - reference_quantiles)), 0.15)
})
