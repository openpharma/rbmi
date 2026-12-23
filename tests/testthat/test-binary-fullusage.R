test_that("binary draws, imputation and pooling use retrieved outcomes and treatment status", {
    skip_if_not(is_core_test())
    skip_if_not_installed("rstan")
    skip_if_not_installed("TruncatedNormal")
    skip_if_not_installed("lpSolve")
    set.seed(391)
    dat <- expand.grid(
        subjid = factor(seq_len(120)),
        visit = factor(c("early", "late"), levels = c("early", "late"))
    )
    id <- as.integer(dat$subjid)
    dat$group <- factor(
        ifelse(id <= 60, "active", "control"),
        levels = c("control", "active")
    )
    dat$status <- as.integer(
        id %% 2 == 0 & (dat$visit == "late" | id %% 4 == 2)
    )
    dat$outcome <- rbinom(nrow(dat), 1, pnorm(.7 - 1.4 * dat$status))
    dat$outcome[id == 2 & dat$visit == "late"] <- NA_integer_
    vars <- set_vars(covariates = "status")
    ice <- data.frame(subjid = "2", visit = "early", strategy = "MAR")
    method <- method_bayes(
        prior_beta_sd = 2,
        n_samples = 2000,
        control = control_bayes(
            warmup = 1000,
            chains = 2,
            thin = 6,
            seed = 732,
            init = 0
        )
    )
    mar <- expect_no_warning(draws(
        dat,
        ice,
        vars,
        method,
        outcome = "binary",
        quiet = TRUE
    ))
    ice$strategy <- "CIR"
    cir <- expect_no_warning(draws(
        dat,
        ice,
        vars,
        method,
        outcome = "binary",
        quiet = TRUE
    ))
    retrieved <- with(mar$data$data, subjid == "2" & visit == "early")
    missing <- with(mar$data$data, subjid == "2" & visit == "late")
    expect_true(mar$binary_design$fit_mask[retrieved])
    expect_false(cir$binary_design$fit_mask[retrieved])
    expect_false(mar$binary_design$fit_mask[missing])
    status_column <- match("status", mar$binary_design$columns)
    expect_lt(
        mean(vapply(
            mar$samples,
            function(x) x$beta[status_column],
            numeric(1)
        )),
        -.7
    )
    actual <- mar$data$data[missing, ]
    on_treatment <- actual
    on_treatment$status <- 0L
    means <- vapply(
        mar$samples,
        function(x) {
            drop(
                binary_design_matrix(
                    rbind(actual, on_treatment),
                    mar$binary_design
                ) %*%
                    x$beta
            )
        },
        numeric(2)
    )
    expect_lt(mean(pnorm(means[1, ])), mean(pnorm(means[2, ])) - .2)

    mar_imp <- impute(mar)
    cir_imp <- impute(
        cir,
        references = c(active = "control", control = "control")
    )
    completed <- extract_imputed_dfs(cir_imp)
    original <- cir$data$data$outcome
    for (imp in list(extract_imputed_dfs(mar_imp), completed)) {
        expect_true(all(vapply(
            imp,
            function(x) {
                !anyNA(x$outcome) &&
                    identical(
                        x$outcome[!is.na(original)],
                        original[!is.na(original)]
                    )
            },
            logical(1)
        )))
    }

    estimates <- analyse(cir_imp, binary_logistic, vars = vars, visits = "late")
    pooled <- pool(estimates)$pars$log_odds_ratio_late
    direct <- vapply(
        completed,
        function(x) {
            fit <- glm(
                outcome ~ group + status,
                data = x[x$visit == "late", ],
                family = binomial()
            )
            c(
                coef(fit)[["groupactive"]],
                vcov(fit)["groupactive", "groupactive"]
            )
        },
        numeric(2)
    )
    m <- ncol(direct)
    est <- mean(direct[1, ])
    between <- var(direct[1, ])
    total <- mean(direct[2, ]) + (1 + 1 / m) * between
    lambda <- (1 + 1 / m) * between / total
    df <- (m - 1) / lambda^2
    expect_gt(between, 0)
    expect_equal(pooled$est, est, tolerance = 1e-7)
    expect_equal(
        unname(pooled$ci),
        est + c(-1, 1) * qt(.975, df) * sqrt(total),
        tolerance = 1e-6
    )
})
