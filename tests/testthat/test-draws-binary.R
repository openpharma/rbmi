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

test_that("binary preparation aligns scheduled predictors and preserves retrieved outcomes", {
    dat <- binary_trial()
    ice <- data.frame(subjid = "a", visit = "late", strategy = "CIR")
    prepared <- prepare_binary_design(dat, ice, set_vars(covariates = "status"))
    row <- with(prepared$data$data, subjid == "a" & visit == "late")
    expect_equal(prepared$design[row, "status"], 1)
    expect_false(prepared$fit_mask[row])
    expect_false(prepared$data$is_missing$a[2])
    ice$strategy <- "MAR"
    expect_true(prepare_binary_design(dat, ice, set_vars())$fit_mask[row])
    dat$outcome[1] <- 2
    expect_error(prepare_binary_design(dat, NULL, set_vars()), "0, 1 or NA")
})

test_that("binary likelihood uses the fit mask and a proper sparse-cell prior", {
    dat <- binary_trial()
    dat$outcome[dat$visit == "late"] <- NA_integer_
    prepared <- prepare_binary_design(dat, NULL, set_vars())
    expect_error(prepare_stan_data_binary(prepared, method_bayes()), "both outcomes")
    stan <- prepare_stan_data_binary(prepared, method_bayes(prior_beta_sd = 2))
    expect_equal(stan$D, 2)
    expect_equal(stan$U, 0)
    expect_equal(stan$R, 8)
    expect_equal(stan$K, 1)
    expect_equal(stan$beta_sd, 2)
    expect_error(draws(dat, vars = set_vars(), method = method_bayes(covariance = "ar1"),
        outcome = "binary"), "covariance")
    expect_error(draws(dat, vars = set_vars(), method = method_bayes(
        control = control_bayes(init = "mmrm")), outcome = "binary"), "requires continuous")
})

test_that("Stan returns paired binary coefficients and correlations", {
    skip_if_not(is_core_test())
    skip_if_not_installed("rstan")
    dat <- binary_trial()
    fit <- suppressWarnings(draws(dat, vars = set_vars(), outcome = "binary", quiet = TRUE,
        method = method_bayes(same_cov = FALSE, prior_beta_sd = 1, n_samples = 20,
            control = control_bayes(warmup = 150, chains = 2, thin = 2, seed = 731))))
    expect_s3_class(fit, "draws_binary")
    expect_length(fit$samples, 20)
    expect_length(fit$samples[[1]]$beta, 4)
    expect_named(fit$samples[[1]]$sigma, levels(dat$group))
    expect_equal(diag(fit$samples[[1]]$sigma$active), c(1, 1))
    expect_length(fit$diagnostics, 2)
})
