test_that("methods", {
    expect_error(
        method_condmean(type = "bootstrap"),
        regexp = "n_samples must be numeric"
    )

    expect_error(
        method_condmean(type = "jackknife", n_samples = 20),
        regexp = "n_samples must be NULL"
    )

    expect_error(
        method_bmlmi(D = 1),
        regexp = "`D` must be a numeric larger than 1"
    )

    expect_equal(
        method_condmean(n_samples = 20)$n_samples,
        20
    )

    expect_equal(
        method_condmean(type = "jackknife")$n_samples,
        NULL
    )

    expect_equal(
        method_bmlmi(B = 10)$B,
        10
    )

    expect_equal(
        method_bmlmi(D = 5)$D,
        5
    )
})

test_that("draws rejects a coefficient prior SD for non-binary outcomes", {
    method <- method_bayes(prior_beta_sd = 2)

    expect_error(
        draws(data = NULL, vars = set_vars(), method = method),
        "`prior_beta_sd` applies to binary outcomes only.",
        fixed = TRUE
    )
    expect_error(
        draws(
            data = NULL,
            vars = set_vars(period = "period", duration = "duration"),
            method = method,
            outcome = "count"
        ),
        "`prior_beta_sd` applies to binary outcomes only.",
        fixed = TRUE
    )
})

test_that("draws rejects non-default covariance settings for count outcomes", {
    vars <- set_vars(period = "period", duration = "duration")

    expect_error(
        draws(
            data = NULL,
            vars = vars,
            method = method_bayes(covariance = "ar1"),
            outcome = "count"
        ),
        "Leave `covariance` at its default for count outcomes",
        fixed = TRUE
    )
    expect_error(
        draws(
            data = NULL,
            vars = vars,
            method = method_bayes(prior_cov = "lkj"),
            outcome = "count"
        ),
        "Leave `prior_cov` at its default for count outcomes",
        fixed = TRUE
    )
})
