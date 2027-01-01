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

test_that("method_bayes accepts a positive finite LKJ shape parameter", {
    expect_null(method_bayes()$lkj_eta)
    expect_identical(method_bayes(lkj_eta = 0.5)$lkj_eta, 0.5)
    for (eta in list(-1, 0, NA_real_, NaN, Inf, numeric(), c(1, 2), "4")) {
        expect_error(method_bayes(lkj_eta = eta), "positive finite number")
    }
})

test_that("method_bayes accepts an eigenvalue lower bound in [0, 1) for binary outcomes only", {
    expect_null(method_bayes()$min_eigen)
    expect_identical(method_bayes(min_eigen = 0)$min_eigen, 0)
    expect_identical(method_bayes(min_eigen = 1e-3)$min_eigen, 1e-3)
    for (eps in list(-1e-3, 1, NA_real_, Inf, numeric(), c(0, 0.1), "0.1")) {
        expect_error(method_bayes(min_eigen = eps), "[0, 1)", fixed = TRUE)
    }
    expect_error(
        draws(NULL, vars = set_vars(), method = method_bayes(min_eigen = 0.1)),
        "`min_eigen` applies to binary outcomes only.",
        fixed = TRUE
    )
})

test_that("draws rejects an explicit LKJ shape parameter for models without LKJ", {
    for (covariance in c("us", "ar1")) {
        expect_error(
            draws(
                NULL,
                vars = set_vars(),
                method = method_bayes(covariance = covariance, lkj_eta = 1)
            ),
            "`lkj_eta` requires",
            fixed = TRUE
        )
    }
    expect_error(
        draws(
            NULL,
            vars = set_vars(period = "period", duration = "duration"),
            method = method_bayes(lkj_eta = 4),
            outcome = "count"
        ),
        "`lkj_eta` requires",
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
