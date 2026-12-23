test_that("the binary callback returns the treatment contrast and Firth resolves separation", {
    dat <- binary_trial()
    at_visit <- dat$visit == "late"
    dat$outcome[at_visit] <- c(1, 1, 1, 0, 1, 0, 0, 0)
    vars <- set_vars(
        group_contrasts = list(
            effect = c("active", "control"),
            twice = c(active = 2, control = -2)
        )
    )
    contrasts <- binary_logistic(dat, vars, "late")
    expect_equal(contrasts$twice_late$est, 2 * contrasts$effect_late$est)
    expect_equal(contrasts$twice_late$se, 2 * contrasts$effect_late$se)
    fit <- contrasts$effect_late
    expect_equal(fit$est, log(9), tolerance = 1e-7)
    expect_equal(fit$se, sqrt(2 + 2 / 3), tolerance = 1e-5)
    expect_equal(fit$df, Inf)
    dat$group <- factor(dat$group, levels = c("control", "active"))
    expect_equal(
        binary_logistic(dat, set_vars(), "late")$log_odds_ratio_late,
        fit
    )
    dat$group <- relevel(dat$group, ref = "active")
    expect_equal(
        binary_logistic(dat, set_vars(), "late")$log_odds_ratio_late$est,
        -fit$est
    )
    dat$outcome[at_visit] <- as.integer(dat$group[at_visit] == "active")
    expect_error(binary_logistic(dat, vars, "late"), "not estimable")
    skip_if_not_installed("brglm2")
    firth <- binary_logistic(dat, vars, "late", method = "firth")
    expect_equal(firth$effect_late$df, Inf)
    expect_equal(firth$effect_late$est, 2 * log(4.5 / .5), tolerance = 1e-6)
})

test_that("binary analysis uses Rubin pooling, exponentiation and custom callbacks", {
    dat <- binary_trial()
    imp <- impute(fixed_binary_draws(dat))
    result <- analyse(imp, binary_logistic, vars = set_vars(), visits = "late")
    expect_s3_class(result, "analysis_binary")
    pooled <- pool(result)
    expect_equal(pooled$transformed_pars$log_odds_ratio_late$est, 1)
    expect_equal(
        pooled$transformed_pars$log_odds_ratio_late$ci,
        exp(pooled$pars$log_odds_ratio_late$ci)
    )
    custom <- analyse(imp, function(data) {
        list(rate = list(est = mean(data$outcome), se = .1, df = 7))
    })
    expect_equal(pool(custom)$pars$rate$est, .5)
    expect_error(
        extract_imputed_dfs(imp, delta = data.frame()),
        "binary outcomes"
    )
    expect_error(analyse(imp, delta = data.frame()), "binary outcomes")
    expect_error(delta_template(imp), "binary outcomes")
})

test_that("three-arm binary analysis pools default and weighted log odds contrasts", {
    arms <- c("placebo", "low", "high")
    dat <- data.frame(
        subjid = factor(seq_len(12)),
        visit = factor("late"),
        group = factor(rep(arms, each = 4), levels = arms),
        outcome = c(1, 0, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0)
    )
    imp <- impute(fixed_binary_draws(dat))
    pooled <- pool(analyse(
        imp,
        binary_logistic,
        vars = set_vars(),
        visits = "late"
    ))
    estimates <- pooled$pars
    rows <- as.data.frame(pooled)
    expect_equal(rows$visit, c("late", "late"))
    expect_equal(rows$group_level_1, c("low", "high"))
    expect_equal(rows$group_level_2, c("placebo", "placebo"))
    expect_named(
        estimates,
        c("log_odds_ratio_late", "log_odds_ratio_alt2_late")
    )
    expect_equal(estimates$log_odds_ratio_late$est, log(3))
    expect_equal(estimates$log_odds_ratio_alt2_late$est, log(9))
    vars <- set_vars(
        group_contrasts = list(
            high_vs_low = c("high", "low"),
            average_vs_placebo = c(placebo = -1, low = .5, high = .5)
        )
    )
    fit <- binary_logistic(dat, vars, "late")
    expect_equal(fit$high_vs_low_late$est, log(3))
    expect_equal(fit$average_vs_placebo_late$est, 1.5 * log(3))
    expect_equal(
        fit$average_vs_placebo_late$se,
        sqrt(4 / 3 + .25 * (1 + 4 / 3)),
        tolerance = 1e-5
    )
    expect_equal(fit$average_vs_placebo_late$df, Inf)
})

test_that("binary analysis selects and pools contrasts in visit order", {
    dat <- binary_trial()
    dat$outcome[dat$visit == "late"] <- c(1, 1, 1, 0, 1, 0, 0, 0)
    imp <- impute(fixed_binary_draws(dat))
    vars <- set_vars(
        group_contrasts = list(active_vs_control = c("active", "control"))
    )
    pooled <- pool(analyse(
        imp,
        binary_logistic,
        vars = vars,
        visits = c("late", "early")
    ))
    rows <- as.data.frame(pooled)
    expect_equal(rows$visit, c("late", "early"))
    expect_named(
        pooled$pars,
        c("active_vs_control_late", "active_vs_control_early")
    )
    expect_equal(pooled$pars$active_vs_control_late$est, log(9))
    expect_equal(pooled$pars$active_vs_control_early$est, 0)
    expect_named(
        binary_logistic(dat, vars),
        c("active_vs_control_early", "active_vs_control_late")
    )
    expect_error(
        binary_logistic(dat, vars, c("early", "unknown")),
        "distinct visits"
    )
})

test_that("default visit order follows observed factor levels regardless of row order", {
    dat <- binary_trial()
    dat$visit <- factor(dat$visit, levels = c("late", "unused", "early"))
    vars <- set_vars()
    expected <- c("log_odds_ratio_late", "log_odds_ratio_early")

    expect_named(binary_logistic(dat, vars), expected)
    expect_named(binary_logistic(dat[rev(seq_len(nrow(dat))), ], vars), expected)
})

test_that("binary fits use the analysis covariates for visit-specific contrasts", {
    skip_if_not_installed("lpSolve")
    set.seed(611)
    dat <- data.frame(
        visit = factor("endpoint"),
        group = factor(rep(c("control", "high", "low"), each = 40)),
        baseline = rnorm(120),
        sex = factor(rep(c("F", "M"), 60))
    )
    dat$outcome <- rbinom(
        120,
        1,
        plogis(dat$baseline + .5 * (dat$group == "high"))
    )
    dat$baseline[1] <- NA_real_
    vars <- set_vars(
        covariates = "baseline * sex",
        group_contrasts = list(high_vs_low = c("high", "low"))
    )
    for (method in c("ml", "firth")) {
        if (method == "firth") {
            skip_if_not_installed("brglm2")
        }
        actual <- binary_logistic(
            dat,
            vars,
            method = method
        )$high_vs_low_endpoint
        dat$group <- relevel(dat$group, "low")
        fit_method <- if (method == "ml") stats::glm.fit else brglm2::brglmFit
        reference <- glm(
            outcome ~ group + baseline * sex,
            data = dat,
            family = binomial(),
            method = fit_method
        )
        expect_equal(actual$est, unname(coef(reference)["grouphigh"]))
        expect_equal(actual$se, sqrt(vcov(reference)["grouphigh", "grouphigh"]))
        expect_equal(actual$df, Inf)
    }
    expect_error(
        binary_logistic(dat, set_vars(covariates = "group * sex")),
        "Interactions"
    )
    expect_error(binary_logistic(dat, set_vars(covariates = "visit")), "Visit")
    dat$predictor <- dat$outcome
    expect_error(
        binary_logistic(dat, set_vars(covariates = "predictor")),
        "separation"
    )
})

test_that("binary contrasts use a fitted profile for inline factors", {
    skip_if_not_installed("lpSolve")
    dat <- expand.grid(group = factor(c("a", "b")), x = 1:2, outcome = 0:1)
    dat$visit <- factor("v")
    dat <- rbind(transform(dat[1, ], x = NA_integer_), dat)
    fit <- glm(outcome ~ group + factor(x), data = dat, family = binomial())
    result <- binary_logistic(dat, set_vars(covariates = "factor(x)"))
    expect_equal(result$log_odds_ratio_v$est, unname(coef(fit)["groupb"]))
    expect_equal(result$log_odds_ratio_v$se, sqrt(vcov(fit)["groupb", "groupb"]))
})
