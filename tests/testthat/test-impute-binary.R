test_that("binary imputation preserves observations and uses the regular extraction contract", {
    skip_if_not_installed("TruncatedNormal")
    dat <- binary_trial()
    dat$outcome[2] <- NA_integer_
    ice <- data.frame(subjid = "b", visit = "late", strategy = "CIR")
    draws <- fixed_binary_draws(dat, ice)
    refs <- c(active = "control", control = "control")
    set.seed(29)
    imp <- impute(draws, references = refs)
    set.seed(29)
    expect_identical(imp$imputations, impute(draws, references = refs)$imputations)
    expect_s3_class(imp, "imputation_binary")
    completed <- extract_imputed_dfs(imp, c(3, 1), idmap = TRUE)
    expect_length(completed, 2)
    original <- draws$data$data$outcome
    for (data in completed) {
        expect_true(all(data$outcome %in% 0:1))
        expect_identical(data$outcome[!is.na(original)], original[!is.na(original)])
        expect_identical(unname(attr(data, "idmap")), draws$data$ids)
    }
    expect_error(impute(draws, refs, data.frame(subjid = "b", strategy = "MAR")), "Refit")
    ice$strategy <- "MAR"
    expect_error(impute(fixed_binary_draws(dat, ice), refs,
        data.frame(subjid = "b", strategy = "CIR")), "Refit")
})

test_that("latent sign conditioning gives the analytic binary response probabilities", {
    skip_if_not_installed("TruncatedNormal")
    rho <- sin(pi / 4)
    pars <- list(mu = c(0, 0), sigma = matrix(c(1, rho, rho, 1), 2))
    set.seed(481)
    rates <- vapply(0:1, function(y) mean(replicate(1000,
        sample_binary_outcomes(c(y, NA), pars))), numeric(1))
    expect_true(all(abs(rates - c(.25, .75)) < .07))
})
