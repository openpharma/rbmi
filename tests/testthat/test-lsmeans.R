library(dplyr)
library(testthat)

test_that("Least square means works as expected", {
    ##### Check that treatment effect is unaffected
    set.seed(101)
    n <- 20
    dat <- tibble(
        c1 = rnorm(n),
        c2 = rnorm(n),
        grp = factor(sample(c("A", "B"), size = n, replace = TRUE)),
        out = rnorm(n, mean = 50 + 3 * f2n(grp) + 4 * c1 + 8 * c2, sd = 4),
        vis = 1
    )

    mod <- lm(out ~ c1 + c2 + grp + c1 * c2, data = dat)

    mod2 <- ancova(
        dat,
        list(
            outcome = "out",
            group = "grp",
            covariates = c("c1", "c2", "c1 * c2"),
            visit = "vis"
        )
    )

    expect_equal(
        coef(mod)[["grpB"]],
        mod2$lsm_alt_1$est - mod2$lsm_ref_1$est
    )

    ####### Comparing directly to emmeans (pre-computed values)

    x <- as.data.frame(emmeans::emmeans(mod, "grp"))

    result_expected <- list(
        list(est = x$emmean[[1]], se = x$SE[[1]], df = x$df[[1]]),
        list(est = x$emmean[[2]], se = x$SE[[2]], df = x$df[[2]])
    )

    result_actual <- list(
        lsmeans(mod, grp = "A", .weights = "equal"),
        lsmeans(mod, grp = "B", .weights = "equal")
    )

    expect_equal(result_actual, result_expected)

    expect_error(
        lsmeans(mod, group = "A"),
        regex = "`group`"
    )
})


test_that("LSmeans (proportional) from rbmi equals means of average prediction", {
    set.seed(124)

    # simulate data
    n <- 40

    mu <- c(5, rep(0, 3))

    sigma <- matrix(rep(0.6, 16), ncol = 4)
    diag(sigma) <- 1

    d <- as.data.frame(
        t(
            replicate(
                n,
                sample_mvnorm(mu = mu, sigma = sigma),
                simplify = "matrix"
            )
        )
    )
    colnames(d) <- paste("x", 1:4, sep = "")

    d$x2 <- cut(d$x2, breaks = c(-Inf, -1, 0, 1, Inf))
    d$x3 <- cut(d$x3, breaks = c(-Inf, 0.5, Inf))
    d$x4 <- cut(d$x4, breaks = c(-Inf, -1, 0, 1, Inf))

    d$trt <- factor(rep(c("Control", "Intervention"), c(10, n - 10)))

    d$y <- 1 *
        d$x1 +
        2 * (d$x2 == "(-1,0]") +
        3 * (d$trt == "Intervention") +
        rnorm(n)

    # LSmeans by hand (predict -> average)
    fit <- lm(y ~ trt + x1 + x2 + x3 + x4, data = d)

    d_ctrl <- d
    d_ctrl$trt <- "Control"
    lsmeans_ctrl <- mean(predict(fit, newdata = d_ctrl))

    d_interv <- d
    d_interv$trt <- "Intervention"
    lsmeans_interv <- mean(predict(fit, newdata = d_interv))

    # LSmeans using rbmi (average -> predict)

    lsmeans_ctrl2 <- lsmeans(fit, trt = "Control")$est
    lsmeans_interv2 <- lsmeans(fit, trt = "Intervention")$est

    expect_equal(lsmeans_ctrl2, lsmeans_ctrl)
    expect_equal(lsmeans_interv2, lsmeans_interv)
})


test_that("LSmeans(proportional) returns equivalent results to 'counterfactual'", {
    set.seed(2412)
    n <- 4000
    dat <- tibble(
        v1 = rnorm(n),
        v2 = rnorm(n),
        v3 = rnorm(n),
        c1 = sample(c("A", "B"), size = n, replace = TRUE, prob = c(0.8, 0.2)),
        c2 = sample(c("Y", "X"), size = n, replace = TRUE, prob = c(0.6, 0.4)),
        c3 = sample(
            c("L", "K", "J"),
            size = n,
            replace = TRUE,
            prob = c(0.2, 0.5, 0.3)
        ),
        error = rnorm(n, 0, 4),
        outcome = 30 +
            5 * v1 +
            3 * v2 +
            2 * v3 +
            8 * v1 * v2 +
            9 * v1 * v3 +
            10 * v2 * v3 +
            12 * v1 * v2 * v3 +
            4 * (c1 == "B") +
            6 * (c2 == "Y") +
            7 * (c1 == "B" & c2 == "Y") +
            13 * (c1 == "B") * v1 +
            15 * (c3 == "K") +
            16 * (c3 == "J") +
            error
    )
    dat$c2 <- factor(dat$c2, levels = c("Y", "X"))
    dat$c3 <- factor(dat$c3, levels = c("L", "K", "J"))
    mod <- lm(outcome ~ (v1 * v2 * v3) + (c1 * c2) + (v1 * c1) + c3, data = dat)

    #
    #
    # Equal
    #
    #
    emod <- suppressMessages({
        as.data.frame(emmeans::emmeans(mod, "c1", weights = "equal"))
    })
    expected <- list(
        "est" = emod[["emmean"]],
        "se" = emod[["SE"]],
        "df" = emod[["df"]]
    )
    lsm1 <- lsmeans(mod, c1 = "A", .weights = "equal")
    lsm2 <- lsmeans(mod, c1 = "B", .weights = "equal")
    actual <- list(
        "est" = c(lsm1$est, lsm2$est),
        "se" = c(lsm1$se, lsm2$se),
        "df" = c(lsm1$df, lsm2$df)
    )
    expect_equal(actual, expected)

    #
    #
    # Proportional
    #
    #
    emod <- suppressMessages({
        as.data.frame(emmeans::emmeans(mod, "c1", weights = "proportional"))
    })
    expected <- list(
        "est" = emod[["emmean"]],
        "se" = emod[["SE"]],
        "df" = emod[["df"]]
    )
    lsm1 <- lsmeans(mod, c1 = "A", .weights = "proportional_em")
    lsm2 <- lsmeans(mod, c1 = "B", .weights = "proportional_em")
    actual <- list(
        "est" = c(lsm1$est, lsm2$est),
        "se" = c(lsm1$se, lsm2$se),
        "df" = c(lsm1$df, lsm2$df)
    )
    expect_equal(actual, expected)

    #
    #
    # Counterfactual
    #
    #
    emod <- suppressMessages({
        as.data.frame(emmeans::emmeans(mod, "c1", counterfactual = "c1"))
    })
    expected <- list(
        "est" = emod[["emmean"]],
        "se" = emod[["SE"]],
        "df" = emod[["df"]]
    )
    lsm1 <- lsmeans(mod, c1 = "A", .weights = "counterfactual")
    lsm2 <- lsmeans(mod, c1 = "B", .weights = "counterfactual")
    actual <- list(
        "est" = c(lsm1$est, lsm2$est),
        "se" = c(lsm1$se, lsm2$se),
        "df" = c(lsm1$df, lsm2$df)
    )
    expect_equal(actual, expected)

    expect_message(
        lsmeans(mod, c1 = "A", .weights = "proportional"),
        "NOTE: The `proportional` weighting scheme is an alias for `counterfactual`"
    )
})


test_that("lsmeans correctly handles case when only using 1 categorical (#412)", {
    set.seed(2412)
    n <- 4000
    dat <- tibble(
        v1 = rnorm(n),
        v2 = rnorm(n),
        v3 = rnorm(n),
        c1 = sample(c("A", "B"), size = n, replace = TRUE, prob = c(0.8, 0.2)),
        error = rnorm(n, 0, 4),
        outcome = 30 +
            5 * v1 +
            3 * v2 +
            2 * v3 +
            8 * v1 * v2 +
            9 * v1 * v3 +
            10 * v2 * v3 +
            12 * v1 * v2 * v3 +
            4 * (c1 == "B") +
            13 * (c1 == "B") * v1 +
            error
    )
    mod <- lm(outcome ~ (v1 * v2 * v3) + (c1), data = dat)

    #
    #
    # Equal
    #
    #
    emod <- suppressMessages({
        as.data.frame(emmeans::emmeans(mod, "c1", weights = "equal"))
    })
    expected <- list(
        "est" = emod[["emmean"]],
        "se" = emod[["SE"]],
        "df" = emod[["df"]]
    )
    lsm1 <- lsmeans(mod, c1 = "A", .weights = "equal")
    lsm2 <- lsmeans(mod, c1 = "B", .weights = "equal")
    actual <- list(
        "est" = c(lsm1$est, lsm2$est),
        "se" = c(lsm1$se, lsm2$se),
        "df" = c(lsm1$df, lsm2$df)
    )
    expect_equal(actual, expected)

    #
    #
    # Proportional
    #
    #
    emod <- suppressMessages({
        as.data.frame(emmeans::emmeans(mod, "c1", weights = "proportional"))
    })
    expected <- list(
        "est" = emod[["emmean"]],
        "se" = emod[["SE"]],
        "df" = emod[["df"]]
    )
    lsm1 <- lsmeans(mod, c1 = "A", .weights = "proportional_em")
    lsm2 <- lsmeans(mod, c1 = "B", .weights = "proportional_em")
    actual <- list(
        "est" = c(lsm1$est, lsm2$est),
        "se" = c(lsm1$se, lsm2$se),
        "df" = c(lsm1$df, lsm2$df)
    )
    expect_equal(actual, expected)

    #
    #
    # Counterfactual
    #
    #
    emod <- suppressMessages({
        as.data.frame(emmeans::emmeans(mod, "c1", counterfactual = "c1"))
    })
    expected <- list(
        "est" = emod[["emmean"]],
        "se" = emod[["SE"]],
        "df" = emod[["df"]]
    )
    lsm1 <- lsmeans(mod, c1 = "A", .weights = "counterfactual")
    lsm2 <- lsmeans(mod, c1 = "B", .weights = "counterfactual")
    actual <- list(
        "est" = c(lsm1$est, lsm2$est),
        "se" = c(lsm1$se, lsm2$se),
        "df" = c(lsm1$df, lsm2$df)
    )
    expect_equal(actual, expected)
})


test_that("lsmeans applies fixes to variables used inside transformations", {
    set.seed(3810)
    n <- 200
    dat <- data.frame(
        age = runif(n, 20, 80),
        region = sample(1:4, n, replace = TRUE),
        grp = factor(sample(c("A", "B"), n, replace = TRUE))
    )
    dat$out <- 0.5 * log(dat$age) + 0.3 * dat$region + (dat$grp == "B") + rnorm(n)

    counterfactual_mean <- function(mod, ...) {
        dat2 <- dat
        fix <- list(...)
        for (var in names(fix)) {
            if (is.factor(dat2[[var]])) {
                dat2[[var]] <- factor(fix[[var]], levels = levels(dat2[[var]]))
            } else {
                dat2[[var]] <- fix[[var]]
            }
        }
        mean(predict(mod, newdata = dat2))
    }

    mod <- lm(out ~ log(age) + factor(region) + grp, data = dat)

    # Counterfactual: fixes of raw variables must flow through the transformation
    expect_equal(
        lsmeans(mod, grp = "A", age = 50, .data = dat)$est,
        counterfactual_mean(mod, grp = "A", age = 50)
    )
    expect_equal(
        lsmeans(mod, grp = "A", region = 3, .data = dat)$est,
        counterfactual_mean(mod, grp = "A", region = 3)
    )
    expect_equal(
        lsmeans(mod, grp = "A", age = 50, region = 3, .data = dat)$est,
        counterfactual_mean(mod, grp = "A", age = 50, region = 3)
    )

    # Without `.data` the raw variables are unavailable so an error must be thrown
    # rather than silently ignoring the fix
    expect_error(lsmeans(mod, grp = "A", age = 50), regexp = "`.data`")
    expect_error(lsmeans(mod, grp = "A", region = 3), regexp = "`.data`")
    expect_error(lsmeans(mod, grp = "A", age = 50, region = 3), regexp = "`.data`")

    # Treatment variable itself wrapped in a transformation
    mod2 <- lm(out ~ age + factor(grp), data = dat)
    expect_equal(
        lsmeans(mod2, grp = "B", .data = dat)$est,
        counterfactual_mean(mod2, grp = "B")
    )

    # Equal / proportional_em: compare against emmeans
    for (wgt in c("equal", "proportional_em")) {
        em <- as.data.frame(emmeans::emmeans(
            mod,
            "grp",
            weights = sub("_em$", "", wgt),
            at = list(age = 50, region = 3)
        ))
        actual <- lsmeans(mod, grp = "A", age = 50, region = 3, .weights = wgt, .data = dat)
        expect_equal(actual$est, em$emmean[em$grp == "A"])
        expect_equal(actual$se, em$SE[em$grp == "A"])
    }
})


# For transformed covariates the lsmeans should match emmeans: numeric covariates
# are set to the mean of the raw variable before being transformed (e.g.
# `log(mean(age))`) and numeric variables wrapped in `factor()` are treated as factors.
fit_tc_model <- function(dat, covariates) {
    lm(
        as.formula(paste("y ~", paste(c(covariates, "grp"), collapse = " + "))),
        data = dat
    )
}

expect_lsm_matches_emmeans <- function(dat, covariates, weights) {
    mod <- fit_tc_model(dat, covariates)
    em <- as.data.frame(
        switch(
            weights,
            counterfactual = emmeans::emmeans(mod, "grp", counterfactual = "grp"),
            equal = emmeans::emmeans(mod, "grp", weights = "equal"),
            proportional_em = emmeans::emmeans(mod, "grp", weights = "proportional")
        )
    )
    for (lvl in c("A", "B")) {
        lsm <- lsmeans(mod, grp = lvl, .weights = weights, .data = dat)
        expect_equal(lsm$est, em$emmean[em$grp == lvl])
        expect_equal(lsm$se, em$SE[em$grp == lvl])
    }
}

lsm_covariate_cases <- list(
    "age + sex" = c("age", "sex"),
    "log(age)" = "log(age)",
    "I(age^2)" = "I(age^2)",
    "poly(age, 2)" = "poly(age, 2)",
    "scale(age)" = "scale(age)",
    "factor(region)" = "factor(region)",
    "age + factor(region)" = c("age", "factor(region)"),
    "interaction(region, sex)" = "interaction(region, sex)",
    "log(age) + factor(region) + sex" = c("log(age)", "factor(region)", "sex"),
    "age + I(age > 50)" = c("age", "I(age > 50)")
)

for (case in names(lsm_covariate_cases)) {
    for (weights in c("counterfactual", "equal", "proportional_em")) {
        local({
            covariates <- lsm_covariate_cases[[case]]
            w <- weights
            test_that(sprintf("lsmeans with %s and weights = '%s' matches emmeans", case, w), {
                expect_lsm_matches_emmeans(make_tc_data(), covariates, w)
            })
        })
    }
}


test_that("lsmeans errors for grid weights if a variable is both continuous and categorical", {
    dat <- make_tc_data()
    for (covariates in list(
        c("age", "cut(age, c(-Inf, 50, Inf))"),
        c("age", "factor(age > 50)")
    )) {
        mod <- fit_tc_model(dat, covariates)
        for (w in c("equal", "proportional_em")) {
            expect_error(
                lsmeans(mod, grp = "A", .weights = w, .data = dat),
                regexp = "`age` is used both as a continuous and a categorical"
            )
        }
        lsm_a <- lsmeans(mod, grp = "A", .data = dat)
        lsm_b <- lsmeans(mod, grp = "B", .data = dat)
        expect_equal(lsm_b$est - lsm_a$est, unname(coef(mod)["grpB"]))
    }
})


test_that("lsmeans errors for rank-deficient models", {
    dat <- make_tc_data()
    mod <- fit_tc_model(dat, c("region", "factor(region)"))
    expect_error(
        lsmeans(mod, grp = "A", .data = dat),
        regexp = "rank-deficient"
    )
    for (w in c("equal", "proportional_em")) {
        expect_error(
            lsmeans(mod, grp = "A", .weights = w, .data = dat),
            regexp = "`region` is used both as a continuous and a categorical"
        )
    }
})


test_that("lsmeans are invariant to the scale of a covariate", {
    set.seed(5)
    n <- 200
    dat <- data.frame(
        grp = factor(sample(c("A", "B"), n, replace = TRUE)),
        insulin = rnorm(n, 60, 15)
    )
    dat$out <- 1 + (dat$grp == "B") + 0.02 * dat$insulin + rnorm(n)
    # Same covariate expressed in a much smaller unit (e.g. pmol/L -> mol/L)
    dat$insulin_si <- dat$insulin * 1e-12

    mod <- lm(out ~ insulin + grp, data = dat)
    mod_si <- lm(out ~ insulin_si + grp, data = dat)

    for (w in c("counterfactual", "equal", "proportional_em")) {
        for (lvl in c("A", "B")) {
            expect_equal(
                lsmeans(mod_si, grp = lvl, .weights = w),
                lsmeans(mod, grp = lvl, .weights = w)
            )
        }
    }
})


test_that("lsmeans support sum and user-defined contrasts on covariates", {
    dat <- make_tc_data()
    contrasts(dat$sex) <- contr.sum(2)
    dat$country <- factor(dat$country, levels = c("DE", "UK", "US"))
    # DE = (0, 0), UK = (1, 0), US = (1, 1): coefficients are the
    # adjusted differences UK - DE and US - UK, respectively.
    contrasts(dat$country) <- matrix(
        c(0, 0,
          1, 0,
          1, 1),
        nrow = 3,
        byrow = TRUE,
        dimnames = list(levels(dat$country), c("UK_vs_DE", "US_vs_UK"))
    )

    for (covariate in c("sex", "country")) {
        for (w in c("counterfactual", "equal", "proportional_em")) {
            expect_no_warning(expect_lsm_matches_emmeans(dat, c("age", covariate), w))
        }
    }
})


test_that("lsmeans for cut() of a covariate average over its distinct values", {
    dat <- make_tc_data()
    mod <- fit_tc_model(dat, c("cut(age, 3)", "sex"))
    for (w in c("equal", "proportional_em")) {
        em <- as.data.frame(suppressMessages(emmeans::emmeans(
            mod,
            "grp",
            weights = sub("_em$", "", w),
            nesting = NULL
        )))
        for (lvl in c("A", "B")) {
            lsm <- lsmeans(mod, grp = lvl, .weights = w, .data = dat)
            expect_equal(lsm$est, em$emmean[em$grp == lvl])
            expect_equal(lsm$se, em$SE[em$grp == lvl])
        }
    }
})
