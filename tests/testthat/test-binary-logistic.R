test_that("the binary callback returns the treatment contrast and Firth resolves separation", {
    dat <- binary_trial()
    at_visit <- dat$visit == "late"
    dat$outcome[at_visit] <- c(1, 1, 1, 0, 1, 0, 0, 0)
    vars <- set_vars(group_contrasts = list(effect = c("active", "control"), twice = c(active = 2, control = -2)))
    contrasts <- binary_logistic(dat, vars, "late")
    expect_equal(contrasts$twice$est, 2 * contrasts$effect$est)
    expect_equal(contrasts$twice$se, 2 * contrasts$effect$se)
    fit <- contrasts$effect
    expect_equal(fit$est, log(9), tolerance = 1e-7)
    expect_equal(fit$se, sqrt(2 + 2 / 3), tolerance = 1e-5)
    expect_equal(fit$df, 6)
    dat$group <- factor(dat$group, levels = c("control", "active"))
    expect_equal(binary_logistic(dat, set_vars(), "late")$log_odds_ratio, fit)
    dat$group <- relevel(dat$group, ref = "active")
    expect_equal(binary_logistic(dat, set_vars(), "late")$log_odds_ratio$est, -fit$est)
    dat$outcome[at_visit] <- as.integer(dat$group[at_visit] == "active")
    expect_error(binary_logistic(dat, vars, "late"), "not estimable")
    skip_if_not_installed("brglm2")
    firth <- binary_logistic(dat, vars, "late", method = "firth")
    expect_equal(firth$effect$est, 2 * log(4.5 / .5), tolerance = 1e-6)
})

test_that("binary analysis uses Rubin pooling, exponentiation and custom callbacks", {
    dat <- binary_trial()
    imp <- impute(fixed_binary_draws(dat))
    result <- analyse(imp, binary_logistic, vars = set_vars(), visit = "late")
    expect_s3_class(result, "analysis_binary")
    pooled <- pool(result)
    expect_equal(pooled$transformed_pars$log_odds_ratio$est, 1)
    expect_equal(pooled$transformed_pars$log_odds_ratio$ci, exp(pooled$pars$log_odds_ratio$ci))
    custom <- analyse(imp, function(data) list(rate = list(est = mean(data$outcome), se = .1, df = 7)))
    expect_equal(pool(custom)$pars$rate$est, .5)
    expect_error(extract_imputed_dfs(imp, delta = data.frame()), "binary outcomes")
    expect_error(analyse(imp, delta = data.frame()), "binary outcomes")
    expect_error(delta_template(imp), "binary outcomes")
})

test_that("three-arm binary analysis pools default and weighted log odds contrasts", {
    arms <- c("placebo", "low", "high")
    dat <- data.frame(
        subjid = factor(seq_len(12)), visit = factor("late"),
        group = factor(rep(arms, each = 4), levels = arms),
        outcome = c(1, 0, 0, 0, 1, 1, 0, 0, 1, 1, 1, 0)
    )
    imp <- impute(fixed_binary_draws(dat))
    estimates <- pool(analyse(imp, binary_logistic, vars = set_vars(), visit = "late"))$pars
    expect_named(estimates, c("log_odds_ratio", "log_odds_ratio_alt2"))
    expect_equal(estimates$log_odds_ratio$est, log(3))
    expect_equal(estimates$log_odds_ratio_alt2$est, log(9))
    vars <- set_vars(group_contrasts = list(
        high_vs_low = c("high", "low"),
        average_vs_placebo = c(placebo = -1, low = .5, high = .5)
    ))
    fit <- binary_logistic(dat, vars, "late")
    expect_equal(fit$high_vs_low$est, log(3))
    expect_equal(fit$average_vs_placebo$est, 1.5 * log(3))
    expect_equal(fit$average_vs_placebo$se, sqrt(4/3 + .25 * (1 + 4/3)), tolerance = 1e-5)
    expect_equal(fit$average_vs_placebo$df, 9)
})
