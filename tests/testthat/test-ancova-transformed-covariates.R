# Tests that ancova() supports covariates transformed within the model formula.
# In each case the treatment effect should equal the corresponding coefficient
# from an equivalent lm() fit.

expect_trt_matches_lm <- function(dat, covariates, lm_formula) {
    res <- ancova(
        dat,
        set_vars(outcome = "y", group = "grp", visit = "visit", covariates = covariates)
    )
    mod <- lm(lm_formula, data = dat)
    expect_equal(res$trt_v1$est, unname(coef(mod)["grpB"]))
    expect_equal(res$trt_v1$se, unname(sqrt(vcov(mod)["grpB", "grpB"])))
    expect_equal(res$trt_v1$est, res$lsm_alt_v1$est - res$lsm_ref_v1$est)
    invisible(res)
}


test_that("numeric covariate wrapped in factor()", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, c("age", "factor(region)"), y ~ age + factor(region) + grp)
})

test_that("numeric covariate wrapped in as.factor()", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, c("age", "as.factor(region)"), y ~ age + as.factor(region) + grp)
})

test_that("numeric covariate wrapped in ordered()", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, "ordered(region)", y ~ ordered(region) + grp)
})

test_that("numeric covariate wrapped in factor() with explicit levels", {
    dat <- make_tc_data()
    expect_trt_matches_lm(
        dat,
        "factor(region, levels = c(3, 2, 1))",
        y ~ factor(region, levels = c(3, 2, 1)) + grp
    )
})

test_that("factor() of a numeric covariate whose mean is not an observed value", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, "factor(site)", y ~ factor(site) + grp)
})

test_that("numeric covariate inside interaction()", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, "interaction(region, sex)", y ~ interaction(region, sex) + grp)
})

test_that("factor() of a numeric covariate interacted with a continuous covariate", {
    dat <- make_tc_data()
    expect_trt_matches_lm(
        dat,
        c("factor(region) * age"),
        y ~ factor(region) * age + grp
    )
})

test_that("factor() of a numeric covariate with three treatment arms", {
    dat <- make_tc_data(n = 300, n_grp = 3)
    res <- expect_trt_matches_lm(dat, c("age", "factor(region)"), y ~ age + factor(region) + grp)
    mod <- lm(y ~ age + factor(region) + grp, data = dat)
    expect_equal(res$trt_alt2_v1$est, unname(coef(mod)["grpC"]))
})

test_that("log() of a numeric covariate", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, c("log(age)", "factor(sex)"), y ~ log(age) + factor(sex) + grp)
})

test_that("cut() of a numeric covariate", {
    dat <- make_tc_data()
    expect_trt_matches_lm(
        dat,
        "cut(age, c(-Inf, 45, 55, Inf))",
        y ~ cut(age, c(-Inf, 45, 55, Inf)) + grp
    )
})

test_that("factor() of logical and character covariates", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, c("factor(flag)", "factor(country)"), y ~ factor(flag) + factor(country) + grp)
})
