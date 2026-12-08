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


# LSmeans with transformed covariates.
#
# Previously `ls_design_equal()` and `ls_design_proportional()` built their grid
# from `model$model`, whose columns are the transformed terms (e.g. `log(age)`,
# `factor(region)`), and then re-evaluated the formula on that grid. The raw
# variables (`age`, `region`) were no longer present, so `weights = "equal"` and
# `weights = "proportional_em"` failed.
#
# The expected values come from emmeans, which `lsmeans()` documents equivalence
# with: numeric covariates are set to the mean of the raw variable before being
# transformed (e.g. `log(mean(age))`), and numeric variables wrapped in
# `factor()` are treated as factors.

expect_lsm_matches_emmeans <- function(dat, covariates, weights) {
    res <- ancova(
        dat,
        set_vars(outcome = "y", group = "grp", visit = "visit", covariates = covariates),
        weights = weights
    )
    mod <- lm(
        as.formula(paste("y ~", paste(c(covariates, "grp"), collapse = " + "))),
        data = dat
    )
    em <- as.data.frame(
        switch(
            weights,
            counterfactual = emmeans::emmeans(mod, "grp", counterfactual = "grp"),
            equal = emmeans::emmeans(mod, "grp", weights = "equal"),
            proportional_em = emmeans::emmeans(mod, "grp", weights = "proportional")
        )
    )
    expect_equal(res$lsm_ref_v1$est, em$emmean[1])
    expect_equal(res$lsm_alt_v1$est, em$emmean[2])
    expect_equal(res$lsm_ref_v1$se, em$SE[1])
    expect_equal(res$lsm_alt_v1$se, em$SE[2])
    invisible(res)
}

lsm_covariate_cases <- list(
    "log(age)" = "log(age)",
    "I(age^2)" = "I(age^2)",
    "poly(age, 2)" = "poly(age, 2)",
    "scale(age)" = "scale(age)",
    "factor(region)" = "factor(region)",
    "age + factor(region)" = c("age", "factor(region)"),
    "interaction(region, sex)" = "interaction(region, sex)",
    "log(age) + factor(region) + sex" = c("log(age)", "factor(region)", "sex")
)

for (case in names(lsm_covariate_cases)) {
    for (weights in c("counterfactual", "equal", "proportional_em")) {
        local({
            covariates <- lsm_covariate_cases[[case]]
            w <- weights
            test_that(sprintf("lsmeans: %s with weights = '%s' matches emmeans", case, w), {
                dat <- make_tc_data()
                expect_lsm_matches_emmeans(dat, covariates, w)
            })
        })
    }
}

test_that("lsmeans control: untransformed covariates match emmeans for all weights", {
    dat <- make_tc_data()
    for (w in c("counterfactual", "equal", "proportional_em")) {
        expect_lsm_matches_emmeans(dat, c("age", "sex"), w)
    }
})


# Ambiguous / rank-deficient uses of the same raw variable.

test_that("lsmeans: numeric variable used as both continuous and categorical errors for grid weights", {
    dat <- make_tc_data()
    for (covariates in list(
        c("age", "cut(age, c(-Inf, 50, Inf))"),
        c("age", "factor(age > 50)")
    )) {
        vars <- set_vars(outcome = "y", group = "grp", visit = "visit", covariates = covariates)
        for (w in c("equal", "proportional_em")) {
            expect_error(
                ancova(dat, vars, weights = w),
                regexp = "`age` is used both as a continuous and a categorical"
            )
        }
        res <- ancova(dat, vars, weights = "counterfactual")
        mod <- lm(
            as.formula(paste("y ~", paste(c(covariates, "grp"), collapse = " + "))),
            data = dat
        )
        expect_equal(res$trt_v1$est, unname(coef(mod)["grpB"]))
        expect_true(is.finite(res$lsm_ref_v1$est))
    }
})

test_that("lsmeans: logical derived via I() is evaluated at the mean like emmeans", {
    dat <- make_tc_data()
    for (w in c("counterfactual", "equal", "proportional_em")) {
        expect_lsm_matches_emmeans(dat, c("age", "I(age > 50)"), w)
    }
})

test_that("lsmeans: rank-deficient model (region + factor(region)) errors instead of returning NA", {
    dat <- make_tc_data()
    vars <- set_vars(
        outcome = "y",
        group = "grp",
        visit = "visit",
        covariates = c("region", "factor(region)")
    )
    expect_error(
        ancova(dat, vars, weights = "counterfactual"),
        regexp = "rank-deficient"
    )
    for (w in c("equal", "proportional_em")) {
        expect_error(
            ancova(dat, vars, weights = w),
            regexp = "`region` is used both as a continuous and a categorical"
        )
    }
})
