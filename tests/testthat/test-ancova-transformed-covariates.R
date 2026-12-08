# Regression tests for transformed covariates in ancova() (follow-up to #597).
#
# Previously ancova_contrast_design() rebuilt covariate values at a reference
# point and failed when a numeric variable was converted to a factor inside the
# formula (e.g. `factor(region)`). The contrast design now only uses the
# `rbmiGroup` coding, so covariates are never re-evaluated.
#
# Each test asserts the *correct* behaviour: the rbmi treatment effect should equal
# the corresponding coefficient from a plain lm() fit.

make_tc_data <- function(n = 200, n_grp = 2, seed = 4101) {
    set.seed(seed)
    grp_levels <- c("A", "B", "C")[seq_len(n_grp)]
    dat <- data.frame(
        visit = "v1",
        age = rnorm(n, 50, 10),
        region = sample(1:3, n, replace = TRUE),
        site = sample(c(10, 20, 30, 40), n, replace = TRUE),
        sex = factor(sample(c("M", "F"), n, replace = TRUE)),
        flag = sample(c(TRUE, FALSE), n, replace = TRUE),
        country = sample(c("UK", "US", "DE"), n, replace = TRUE),
        grp = factor(sample(grp_levels, n, replace = TRUE), levels = grp_levels),
        stringsAsFactors = FALSE
    )
    dat$y <- rnorm(n, 2 * (dat$grp == "B") + 0.1 * dat$age + dat$region)
    dat
}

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


test_that("issue: numeric covariate wrapped in factor() (reported case)", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, c("age", "factor(region)"), y ~ age + factor(region) + grp)
})

test_that("variant: numeric covariate wrapped in as.factor()", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, c("age", "as.factor(region)"), y ~ age + as.factor(region) + grp)
})

test_that("variant: numeric covariate wrapped in ordered()", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, "ordered(region)", y ~ ordered(region) + grp)
})

test_that("variant: factor() with explicit levels (mean drops row -> wrong-size design)", {
    dat <- make_tc_data()
    expect_trt_matches_lm(
        dat,
        "factor(region, levels = c(3, 2, 1))",
        y ~ factor(region, levels = c(3, 2, 1)) + grp
    )
})

test_that("variant: numeric covariate whose mean is not an observed value", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, "factor(site)", y ~ factor(site) + grp)
})

test_that("variant: numeric covariate inside interaction()", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, "interaction(region, sex)", y ~ interaction(region, sex) + grp)
})

test_that("variant: factor(numeric) combined with a covariate interaction", {
    dat <- make_tc_data()
    expect_trt_matches_lm(
        dat,
        c("factor(region) * age"),
        y ~ factor(region) * age + grp
    )
})

test_that("variant: factor(numeric) with three treatment arms", {
    dat <- make_tc_data(n = 300, n_grp = 3)
    res <- expect_trt_matches_lm(dat, c("age", "factor(region)"), y ~ age + factor(region) + grp)
    mod <- lm(y ~ age + factor(region) + grp, data = dat)
    expect_equal(res$trt_alt2_v1$est, unname(coef(mod)["grpC"]))
})


# Controls: transformed covariates that already work on main, kept to guard
# against regressions when the above is fixed.

test_that("control: log(age) (fixed in #597)", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, c("log(age)", "factor(sex)"), y ~ log(age) + factor(sex) + grp)
})

test_that("control: cut() of a numeric covariate", {
    dat <- make_tc_data()
    expect_trt_matches_lm(
        dat,
        "cut(age, c(-Inf, 45, 55, Inf))",
        y ~ cut(age, c(-Inf, 45, 55, Inf)) + grp
    )
})

test_that("control: factor() of logical and character covariates (contrast)", {
    dat <- make_tc_data()
    expect_trt_matches_lm(dat, c("factor(flag)", "factor(country)"), y ~ factor(flag) + factor(country) + grp)
})
