test_that("Rubin's rules", {
    set.seed(101)
    ests <- rnorm(100)
    ses <- rnorm(100, mean = 10, sd = 1)
    v_com <- seq(1, 1000, by = 100)
    n <- seq(16, 1015, by = 100)
    k <- 15

    actual_res <- sapply(
        v_com,
        function(i) rubin_rules(ests, ses, i, method = "barnard-rubin"),
        simplify = FALSE
    )

    expect_equal(actual_res, mice_res1)

    # check when no variability in estimates (i.e. when no missing values)
    ests_allequal <- rep(0, 100)

    actual_res <- sapply(
        v_com,
        function(i) {
            rubin_rules(ests_allequal, ses, i, method = "barnard-rubin")
        },
        simplify = FALSE
    )
    expect_equal(actual_res, mice_res2, tolerance = 10e-4)

    # check when v_com <- Inf
    v_com <- Inf
    actual_res <- rubin_rules(ests, ses, v_com, method = "barnard-rubin")
    expect_equal(actual_res, mice_res3)

    # when v_com = NA or v_com = Inf and there are no missing values, df = Inf
    v_com <- c(Inf, NA)
    actual_res <- sapply(
        v_com,
        function(i) {
            rubin_rules(ests_allequal, ses, i, method = "barnard-rubin")$df
        }
    )

    expect_true(all(actual_res == Inf))

    # if ses are all NA, then results are only for point estimate
    ses <- rep(NA, 100)
    v_com <- Inf
    expect_equal(
        rubin_rules(ests, ses, v_com, method = "barnard-rubin"),
        list(
            est_point = mean(ests),
            var_t = NA,
            df = NA
        )
    )
})

test_that("original Rubin degrees of freedom are calculated correctly", {
    M <- 10
    var_b <- 2
    var_w <- 5
    var_t <- var_w + (1 + 1 / M) * var_b
    r <- (1 + 1 / M) * var_b / var_w

    expect_equal(
        rubin_orig_df(v_com = 20, var_b = var_b, var_t = var_t, M = M),
        (M - 1) * (1 + 1 / r)^2
    )
    expect_equal(
        rubin_orig_df(v_com = 20, var_b = 0, var_t = var_w, M = M),
        Inf
    )
    expect_equal(
        rubin_orig_df(v_com = Inf, var_b = var_b, var_t = var_t, M = M),
        rubin_orig_df(v_com = 5, var_b = var_b, var_t = var_t, M = M)
    )
})

test_that("rubin_orig_df gives expected error about incompatible inputs", {
    M <- 10
    var_b <- 3
    var_t <- 2

    expect_error(
        rubin_orig_df(v_com = 99, var_b = var_b, var_t = var_t, M = M),
        "(M * var_t) must be larger than ((M + 1) * var_b)",
        fixed = TRUE
    )
})

test_that("Rubin pooling uses pooled t inference for count and continuous outcomes", {
    estimates <- c(0.2, 0.7, 1.1, 0.5)
    standard_errors <- c(0.20, 0.25, 0.22, 0.24)
    analysis_results <- lapply(seq_along(estimates), function(i) {
        list(trt = list(est = estimates[i], se = standard_errors[i], df = Inf))
    })

    for (df_method in c("barnard-rubin", "rubin")) {
        rubin <- rubin_rules(
            estimates,
            standard_errors,
            Inf,
            method = df_method
        )
        expect_true(is.finite(rubin$df))
        expected_se <- sqrt(rubin$var_t)
        expected <- list(
            est = rubin$est_point,
            ci = rubin$est_point + c(-1, 1) * qt(0.975, rubin$df) * expected_se,
            se = expected_se,
            pvalue = 2 * pt(-abs(rubin$est_point / expected_se), df = rubin$df)
        )

        for (outcome_type in c("count", "continuous")) {
            analysis <- as_analysis(
                results = analysis_results,
                method = method_bayes(n_samples = length(analysis_results)),
                outcome_type = outcome_type
            )
            observed <- pool(analysis, rubin_df_method = df_method)

            expect_equal(observed$pars$trt, expected)
        }
    }
})


test_that("Rubin pooling has the normal limit when pooled df is infinite", {
    analysis_results <- rep(
        list(list(trt = list(est = 0.5, se = 0.2, df = Inf))),
        4
    )
    expected <- list(
        est = 0.5,
        ci = 0.5 + c(-1, 1) * qnorm(0.975) * 0.2,
        se = 0.2,
        pvalue = 2 * pnorm(-abs(0.5 / 0.2))
    )

    for (df_method in c("barnard-rubin", "rubin")) {
        for (outcome_type in c("count", "continuous")) {
            analysis <- as_analysis(
                results = analysis_results,
                method = method_bayes(n_samples = length(analysis_results)),
                outcome_type = outcome_type
            )
            observed <- pool(analysis, rubin_df_method = df_method)

            expect_equal(observed$pars$trt, expected)
        }
    }
})


test_that("Rubin pooling retains t inference for finite complete-data df", {
    results <- structure(
        list(
            est = c(0.2, 0.7, 1.1, 0.5),
            se = c(0.20, 0.25, 0.22, 0.24),
            df = rep(80, 4)
        ),
        class = "rubin"
    )
    rubin <- rubin_rules(results$est, results$se, 80, method = "barnard-rubin")
    expected_se <- sqrt(rubin$var_t)
    expected <- list(
        est = rubin$est_point,
        ci = rubin$est_point + c(-1, 1) * qt(0.975, rubin$df) * expected_se,
        se = expected_se,
        pvalue = 2 *
            pt(
                -abs(rubin$est_point / expected_se),
                df = rubin$df
            )
    )

    observed <- pool_internal(
        results,
        conf.level = 0.95,
        alternative = "two.sided",
        type = "percentile",
        D = NULL,
        rubin_df_method = "barnard-rubin"
    )

    expect_equal(observed, expected)
})


test_that("pool retains and reports transformed parameters separately", {
    analysis_results <- list(
        list(p1 = list(est = log(2), se = 0.20, df = Inf)),
        list(p1 = list(est = log(3), se = 0.25, df = Inf))
    )
    original_analysis <- as_analysis(
        results = analysis_results,
        method = method_bayes(n_samples = 2)
    )
    transformed_analysis <- as_analysis(
        results = analysis_results,
        method = method_bayes(n_samples = 2),
        transform = use_transform(exp(x))
    )

    original <- pool(original_analysis)
    transformed <- pool(transformed_analysis)
    expected <- original$pars$p1
    observed <- transformed$transformed_pars$p1

    expect_equal(transformed$pars, original$pars)
    expect_equal(observed$est, exp(expected$est))
    expect_equal(observed$ci, exp(expected$ci))
    expect_equal(observed$se, exp(expected$est) * expected$se)
    expect_equal(observed$pvalue, expected$pvalue)
    expect_equal(
        as.data.frame(transformed, scale = "original"),
        as.data.frame(original)
    )
    expect_equal(
        as.data.frame(transformed)$est,
        exp(as.data.frame(original)$est)
    )
    expect_output(
        print(transformed),
        "transformed to the exp(x) scale",
        fixed = TRUE
    )
    transformed$transform$scale <- "rate"
    expect_output(print(transformed), "transformed to the rate scale")
    expect_output(
        print(transformed, scale = "transformed"),
        "transformed to the rate scale"
    )
    original_print <- capture.output(print(transformed, scale = "original"))
    expect_false(any(grepl(
        "transformed to|transformation applied",
        original_print
    )))
    expect_error(
        as.data.frame(original, scale = "transformed"),
        "Transformed results are unavailable"
    )
    expect_error(
        print(original, scale = "transformed"),
        "Transformed results are unavailable"
    )
})


for (count_alternative in c("two.sided", "greater", "less")) {
    test_that(
        paste("pool supports count models with alternative", count_alternative),
        {
            # Match the log-scale results and reporting transformation supplied by
            # neg_bin_regression(), without requiring MCMC draws or imputation.
            analysis <- as_analysis(
                results = list(
                    list(rate_ratio = list(est = log(2), se = 0.20, df = Inf)),
                    list(rate_ratio = list(est = log(3), se = 0.25, df = Inf))
                ),
                method = method_bayes(n_samples = 2),
                outcome_type = "count",
                transform = attr(neg_bin_regression, "transform")
            )
            untransformed <- analysis
            untransformed$transform <- NULL
            original <- pool(untransformed, alternative = count_alternative)
            pooled <- pool(analysis, alternative = count_alternative)
            expected <- original$pars$rate_ratio
            observed <- pooled$transformed_pars$rate_ratio

            expect_equal(pooled$pars, original$pars)
            expect_equal(observed$est, exp(expected$est))
            expect_equal(observed$ci, exp(expected$ci))
            expect_equal(observed$se, exp(expected$est) * expected$se)
            expect_equal(observed$pvalue, expected$pvalue)
        }
    )
}


test_that("pool orders confidence limits after a decreasing transformation", {
    analysis <- as_analysis(
        results = list(
            list(p1 = list(est = 2, se = 0.20, df = Inf)),
            list(p1 = list(est = 3, se = 0.25, df = Inf))
        ),
        method = method_bayes(n_samples = 2),
        transform = use_transform(-x)
    )

    for (alternative in c("two.sided", "greater", "less")) {
        pooled <- pool(analysis, alternative = alternative)
        original <- pooled$pars$p1
        transformed <- pooled$transformed_pars$p1

        expect_equal(transformed$ci, rev(-original$ci))
        expect_lte(transformed$ci[1], transformed$ci[2])
        expect_equal(transformed$est, -original$est)
        expect_equal(transformed$se, original$se)
        expect_equal(transformed$pvalue, original$pvalue)
    }
})


test_that("pool rejects transformations that are not monotone over a confidence interval", {
    analysis <- as_analysis(
        results = list(
            list(p1 = list(est = -0.1, se = 1, df = Inf)),
            list(p1 = list(est = 0.1, se = 1, df = Inf))
        ),
        method = method_bayes(n_samples = 2),
        transform = use_transform(x^2)
    )

    expect_error(
        pool(analysis),
        "must be monotone over the pooled confidence interval"
    )
})


test_that("transformation supports estimate-only results and retains df", {
    analysis <- as_analysis(
        results = list(
            list(p1 = list(est = log(2))),
            list(p1 = list(est = log(3))),
            list(p1 = list(est = log(4)))
        ),
        method = method_condmean(n_samples = 2),
        transform = use_transform(exp(x))
    )
    observed <- pool(analysis, type = "normal")

    expect_true(is.finite(observed$transformed_pars$p1$est))
    expect_equal(
        observed$transformed_pars$p1$se,
        observed$transformed_pars$p1$est * observed$pars$p1$se
    )
    expect_equal(
        transform_pooled_par(
            list(
                est = log(2),
                ci = log(c(1.5, 2.5)),
                se = 0.1,
                pvalue = 0.05,
                df = 12
            ),
            use_transform(exp(x))
        )$df,
        12
    )
})


test_that("pval_percentile", {
    est <- c(0, rep(1, 3))
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 0.2, "pval_less" = 1)
    expect_equal(pvals, expected)

    est <- rep(0, 4)
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 1, "pval_less" = 1)
    expect_equal(pvals, expected)

    est <- c(0, rep(-1, 3))
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 1, "pval_less" = 0.2)
    expect_equal(pvals, expected)

    est <- rep(1, 4)
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 0, "pval_less" = 1)
    expect_equal(pvals, expected)

    est <- rep(-1, 4)
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 1, "pval_less" = 0)
    expect_equal(pvals, expected)

    # Multiple tied zeros: return the largest alpha with q_alpha = 0
    # (and analogously for pval_less)
    est <- c(-1, 0, 0, 0, 1)
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 4 / 6, "pval_less" = 4 / 6)
    expect_equal(pvals, expected)

    est <- c(0, 0, 1, 1)
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 2 / 5, "pval_less" = 1)
    expect_equal(pvals, expected)

    est <- c(-1, -1, 0, 0)
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 1, "pval_less" = 2 / 5)
    expect_equal(pvals, expected)

    # Boundary side is 1, other side follows the ranks of the zeros
    est <- c(0, 0, 0, 1, 2)
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 0.5, "pval_less" = 1)
    expect_equal(pvals, expected)

    est <- c(-1, -1, 0, 0, 0)
    pvals <- pval_percentile(est)
    expected <- c("pval_greater" = 1, "pval_less" = 0.5)
    expect_equal(pvals, expected)

    # Heavily zero-tied symmetric draws must not yield a significant p-value
    best <- c(0, -1, rep(0, 98), 1)
    res_two <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.95,
        alternative = "two.sided",
        type = "percentile"
    )
    expect_equal(res_two$ci, c(0, 0))
    expect_equal(res_two$pvalue, 1)

    set.seed(101)
    est <- rnorm(10000)
    pvals <- pval_percentile(est)
    expect_true(all(pvals > 0.485 & pvals < 0.515)) # the "true" p-values are 0.5
})

test_that("percentile bootstrap p-values agree with one-sided limits near the cutoff", {
    # These draws place the type-6 quantile just either side of zero at the
    # 5% cutoff, where the previous root-finding tolerance could flip the test.
    excludes_zero <- c(-2, -1, 4.0004, rep(80, 40))
    contains_zero <- c(-3, -3, -1.5, 1.5 * (3 / 17) * 0.9999, rep(27, 72))

    # At 95%, "greater" uses the 5th percentile as its lower confidence bound.
    greater_excludes_zero <- pool_bootstrap_percentile(
        c(1, excludes_zero), 0.95, "greater"
    )
    expect_gt(greater_excludes_zero$ci[[1]], 0)
    expect_lt(greater_excludes_zero$pvalue, 0.05)

    greater_contains_zero <- pool_bootstrap_percentile(
        c(1, contains_zero), 0.95, "greater"
    )
    expect_lt(greater_contains_zero$ci[[1]], 0)
    expect_gt(greater_contains_zero$pvalue, 0.05)

    # Negating the estimates gives the matching "less" cases:
    less_excludes_zero <- pool_bootstrap_percentile(
        -c(1, excludes_zero), 0.95, "less"
    )
    expect_lt(less_excludes_zero$ci[[2]], 0)
    expect_lt(less_excludes_zero$pvalue, 0.05)

    less_contains_zero <- pool_bootstrap_percentile(
        -c(1, contains_zero), 0.95, "less"
    )
    expect_gt(less_contains_zero$ci[[2]], 0)
    expect_gt(less_contains_zero$pvalue, 0.05)
})

test_that("tied-zero p-values are invariant to contrast sign", {
    draws <- c(0, 0, rep(1, 77))
    pvalue <- function(sign) {
        pool_bootstrap_percentile(c(sign, sign * draws), 0.95, "two.sided")$pvalue
    }
    expect_identical(vapply(c(1, -1), pvalue, numeric(1)), c(0.05, 0.05))

    for (est in list(
        c(0, 0, rep(1, 77)),
        c(-2, 0, 0, 0, 3, 5),
        c(-1, -1, 0, 0, 0),
        c(-3, 0, 1, 0, 2, 0, 4)
    )) {
        expect_identical(
            unname(pval_percentile(est)),
            rev(unname(pval_percentile(-est)))
        )
    }
})

test_that("get_ests_bmlmi", {
    ests <- rnorm(100)
    D <- 5

    res <- get_ests_bmlmi(ests, D)

    expect_true(is.list(res))
    expect_length(res, 3)
    expect_true(all(!is.na(res)))
    expect_true(all(!is.null(res)))
    expect_true(all(sapply(res, is.numeric)))
    expect_true(all(sapply(res, function(x) length(x) == 1)))
    expect_equal(round(res$est_point, 4), round(mean(ests), 4))

    D <- 3
    expect_error(
        get_ests_bmlmi(ests, D),
        regexp = "length of `ests` must be a multiple of `D`"
    )

    D <- 1
    expect_error(
        get_ests_bmlmi(ests, D),
        regexp = "`D` must be a numeric larger than 1"
    )

    ## Re-implement bmlmi Var & df implementations to ensure no
    ## small silly coding errors
    local_bmlmi <- function(x, D) {
        B <- length(x) / D
        M <- matrix(x, ncol = D, byrow = TRUE)
        point <- mean(M)
        est_B <- rowMeans(M)
        SSW <- sum(sweep(M, 1, est_B)^2)
        SSB <- D * sum((est_B - mean(est_B))^2)
        MSW <- SSW / ((B * D) - B)
        MSB <- SSB / (B - 1)
        V <- (1 / D) * (MSB * (1 + 1 / B) - MSW)
        df_num <- ((MSB * (B + 1)) - (MSW * B))^2
        df_den_1 <- ((MSB^2) * ((B + 1)^2)) / (B - 1)
        df_den_2 <- (MSW^2 * B) / (D - 1)
        df <- df_num / (df_den_1 + df_den_2)
        list(
            est_point = point,
            est_var = V,
            df = max(3, df)
        )
    }

    set.seed(3713)
    x <- c(
        rnorm(100, 10, sd = 2),
        rnorm(100, 5, sd = 7),
        rnorm(100, 20, sd = 3),
        rnorm(100, 30, sd = 4)
    )
    D <- 4
    expect_equal(
        local_bmlmi(x, D),
        get_ests_bmlmi(x, D)
    )

    set.seed(13)
    D <- 4
    x <- rnorm(100, 10, sd = 2)
    expect_equal(
        local_bmlmi(x, D),
        get_ests_bmlmi(x, D)
    )
})


test_that("pool", {
    set.seed(101)

    mu <- 0
    sd <- 1
    n <- 2000
    n_boot <- 5000
    vals <- rnorm(n, mu, sd)

    runanalysis <- function(x) {
        list("p1" = list(est = mean(x), se = sqrt(var(x) / length(x)), df = NA))
    }

    ########  Bootstrap
    results_boot <- as_analysis(
        method = method_condmean(n_samples = 5000),
        results = append(
            list(results = runanalysis(vals)),
            lapply(
                seq_len(n_boot),
                function(x) runanalysis(sample(vals, size = n, replace = TRUE))
            )
        )
    )

    ########  Jackknife
    results_jack <- as_analysis(
        method = method_condmean(type = "jackknife"),
        results = append(
            list(runanalysis(vals)),
            lapply(seq_len(n), function(i) runanalysis(vals[-i]))
        )
    )

    ###### reference CIs
    real_mu <- mean(vals)
    real_se <- sqrt(var(vals) / n)

    boot_norm <- pool(results_boot, type = "normal")
    boot_perc <- pool(results_boot, type = "percentile")
    jack <- pool(results_jack)

    expect_results <- function(res, real_mu, real_se) {
        conf <- res$conf.level

        pars <- res$pars[[1]]

        real_ci <- real_mu +
            c(-1, 1) * qnorm((1 - (1 - conf) / 2) * 1.005) * real_se
        ci <- pars$ci

        expect_true(real_ci[1] < ci[1] & real_ci[2] > ci[2])

        expect_true((real_mu - abs(real_mu * 0.01)) < pars$est)
        expect_true((real_mu + abs(real_mu * 0.01)) > pars$est)
    }

    expect_results(boot_norm, real_mu, real_se)
    expect_results(boot_perc, real_mu, real_se)
    expect_results(jack, real_mu, real_se)

    x1 <- pool(results_boot, type = "normal", alternative = "less")
    x2 <- pool(results_boot, type = "percentile", alternative = "less")
    expect_false(identical(x1, x2))
})

test_that("Pool (Rubin) works as expected when se = NA in analysis model", {
    set.seed(101)

    mu <- 0
    sd <- 1
    n <- 2000
    vals <- rnorm(n, mu, sd)
    real_mu <- mean(vals)

    runanalysis <- function(x) {
        list("p1" = list(est = mean(x), se = NA, df = NA))
    }

    results_bayes <- as_analysis(
        method = method_bayes(n_samples = 5000),
        results = lapply(
            seq_len(5000),
            function(x) runanalysis(sample(vals, size = n, replace = TRUE))
        )
    )
    bayes <- pool(results_bayes)
    bayes2 <- pool(results_bayes, conf.level = 0.8)
    bayes3 <- pool(results_bayes, alternative = "greater")

    expect_equal(
        bayes$pars$p1,
        list(
            est = real_mu,
            ci = as.numeric(c(NA, NA)),
            se = as.numeric(NA),
            pvalue = as.numeric(NA)
        ),
        tolerance = 1e-2
    )

    expect_equal(
        bayes2$pars$p1,
        list(
            est = real_mu,
            ci = as.numeric(c(NA, NA)),
            se = as.numeric(NA),
            pvalue = as.numeric(NA)
        ),
        tolerance = 1e-2
    )

    expect_equal(
        bayes3$pars$p1,
        list(
            est = real_mu,
            ci = as.numeric(c(NA, NA)),
            se = as.numeric(NA),
            pvalue = as.numeric(NA)
        ),
        tolerance = 1e-2
    )

    runanalysis <- function(x) {
        list("p1" = list(est = mean(x), se = NA, df = Inf))
    }

    results_bayes <- as_analysis(
        method = method_bayes(n_samples = 5000),
        results = lapply(
            seq_len(5000),
            function(x) runanalysis(sample(vals, size = n, replace = TRUE))
        )
    )
    bayes <- pool(results_bayes)
    bayes2 <- pool(results_bayes, conf.level = 0.8)
    bayes3 <- pool(results_bayes, alternative = "greater")

    expect_equal(
        bayes$pars$p1,
        list(
            est = real_mu,
            ci = as.numeric(c(NA, NA)),
            se = as.numeric(NA),
            pvalue = as.numeric(NA)
        ),
        tolerance = 1e-2
    )

    expect_equal(
        bayes2$pars$p1,
        list(
            est = real_mu,
            ci = as.numeric(c(NA, NA)),
            se = as.numeric(NA),
            pvalue = as.numeric(NA)
        ),
        tolerance = 1e-2
    )

    expect_equal(
        bayes3$pars$p1,
        list(
            est = real_mu,
            ci = as.numeric(c(NA, NA)),
            se = as.numeric(NA),
            pvalue = as.numeric(NA)
        ),
        tolerance = 1e-2
    )
})

test_that("pool selects the requested Rubin degrees-of-freedom method", {
    runanalysis <- function(est) {
        list("p1" = list(est = est, se = 1, df = 10))
    }
    results <- as_analysis(
        method = method_approxbayes(n_samples = 3),
        results = lapply(c(1, 2, 4), runanalysis)
    )

    modern <- pool(results, rubin_df_method = "barnard-rubin")
    original <- pool(results, rubin_df_method = "rubin")

    expect_equal(modern$pars$p1$est, original$pars$p1$est)
    expect_equal(modern$pars$p1$se, original$pars$p1$se)
    expect_false(isTRUE(all.equal(modern$pars$p1$ci, original$pars$p1$ci)))
    expect_error(
        pool(results, rubin_df_method = "unknown"),
        "'arg' should be one of"
    )
})

test_that("mcse preserves the pooled Rubin degrees-of-freedom method", {
    set.seed(1)
    analysis <- as_analysis(
        method = method_approxbayes(n_samples = 5),
        results = lapply(rnorm(5), function(est) {
            list(p1 = list(est = est, se = 1, df = 10))
        })
    )

    for (df_method in c("barnard-rubin", "rubin")) {
        pooled <- pool(analysis, rubin_df_method = df_method)
        expect_identical(pooled$rubin_df_method, df_method)
        expect_output(
            print(pooled),
            paste("Rubin df method:", df_method),
            fixed = TRUE
        )
        expect_output(
            print(pooled),
            "Number of Results Combined: 5",
            fixed = TRUE
        )

        leave_one_out <- lapply(seq_len(5), function(i) {
            reduced <- analysis
            reduced$results <- structure(
                analysis$results[-i],
                class = class(analysis$results)
            )
            reduced$method$n_samples <- 4L
            pool(reduced, rubin_df_method = df_method)$pars
        })
        expect_equal(
            mcse(pooled, analysis)$pars,
            mcse_combine_all_pars(leave_one_out)
        )
    }

    pooled <- pool(analysis)
    legacy <- pooled
    legacy$rubin_df_method <- NULL
    expect_equal(mcse(legacy, analysis), mcse(pooled, analysis))
    expect_output(print(legacy), "Rubin df method: barnard-rubin", fixed = TRUE)
    expect_equal(
        mcse_jackknife(analysis, 1L, 0.95, "two.sided"),
        mcse_jackknife(analysis, 1L, 0.95, "two.sided", "barnard-rubin")
    )
})

test_that("pool_internal.rubin passes on the Rubin method", {
    results <- structure(
        list(est = c(1, 2, 4), se = c(1, 1, 1), df = c(10, 10, 10)),
        class = c("rubin", "list")
    )
    args <- list(
        results = results,
        conf.level = 0.95,
        alternative = "two.sided",
        type = "percentile",
        D = NULL
    )

    modern <- do.call(
        pool_internal.rubin,
        c(args, rubin_df_method = "barnard-rubin")
    )
    original <- do.call(pool_internal.rubin, c(args, rubin_df_method = "rubin"))
    modern_rules <- rubin_rules(
        results$est,
        results$se,
        10,
        method = "barnard-rubin"
    )
    original_rules <- rubin_rules(
        results$est,
        results$se,
        10,
        method = "rubin"
    )

    expect_equal(modern$se, sqrt(modern_rules$var_t))
    expect_equal(original$se, sqrt(original_rules$var_t))
    expect_equal(
        modern$ci,
        modern$est + c(-1, 1) * qt(0.975, modern_rules$df) * modern$se
    )
    expect_equal(
        original$ci,
        original$est + c(-1, 1) * qt(0.975, original_rules$df) * original$se
    )
})

test_that("pool BMLMI estimates", {
    set.seed(100)

    mu <- 0
    sd <- 1
    n <- 500
    B <- 1000
    D <- 10

    data <- rnorm(n, mu, sd)

    ############ NO MISSING VALUES

    boot_data <- lapply(
        seq.int(B),
        function(x) sample(data, size = n, replace = TRUE)
    )
    vals <- lapply(
        boot_data,
        function(x) {
            lapply(seq.int(D), function(y) {
                mu_est <- mean(x, na.rm = TRUE)
                sd_est <- sd(x, na.rm = TRUE)
                x[is.na(x)] <- rnorm(sum(is.na(x)), mu_est, sd_est) # impute
                return(x)
            })
        }
    ) |>
        unlist(recursive = FALSE)

    runanalysis <- function(x) {
        list("p1" = list(est = mean(x), se = sqrt(var(x) / length(x)), df = NA))
    }

    ########  BMLMI
    results_bmlmi <- as_analysis(
        method = method_bmlmi(B = B, D = D),
        results = lapply(
            vals,
            runanalysis
        )
    )

    real_mu <- mean(sapply(vals, mean))

    means_per_boot <- lapply(
        split(vals, rep(seq.int(B), each = D)),
        function(x) sapply(x, function(y) mean(y))
    )
    # within bootstrap variability (0 if no missing values)
    var_within <- mean(sapply(means_per_boot, function(x) var(x)))
    real_se <- sqrt(
        mean(sapply(vals[seq(1, B * D, by = D)], function(x) var(x) / n)) +
            var_within
    )

    # real_se is the sum of the within and between bootstrap variability.
    # It should be similar to the se estimate from the bmlmi pooling method
    # (exact equality is not proven)

    pooled_res <- pool(results_bmlmi)

    expect_results <- function(res, real_mu, real_se) {
        conf <- res$conf.level

        pars <- res$pars[[1]]

        real_ci <- real_mu +
            c(-1, 1) * qnorm((1 - (1 - conf) / 2) * 1.005) * real_se
        ci <- pars$ci

        expect_true(real_ci[1] < ci[1] & real_ci[2] > ci[2])

        expect_true((real_mu - abs(real_mu * 0.01)) < pars$est)
        expect_true((real_mu + abs(real_mu * 0.01)) > pars$est)
    }

    expect_results(pooled_res, real_mu = real_mu, real_se = real_se)

    ############### WITH MISSING VALUES

    data[1:ceiling(n / 5)] <- NA # 20% missing values
    boot_data <- lapply(
        seq.int(B),
        function(x) sample(data, size = n, replace = TRUE)
    )
    vals_list <- lapply(
        boot_data,
        function(x) {
            lapply(seq.int(D), function(y) {
                mu_est <- mean(x, na.rm = TRUE)
                sd_est <- sd(x, na.rm = TRUE)
                x[is.na(x)] <- rnorm(sum(is.na(x)), mu_est, sd_est) # impute
                return(x)
            })
        }
    )
    vals <- unlist(vals_list, recursive = FALSE)

    ########  BMLMI
    results_bmlmi <- as_analysis(
        method = method_bmlmi(B = B, D = D),
        results = lapply(
            vals,
            runanalysis
        )
    )

    real_mu <- mean(sapply(vals, mean))

    means_per_boot <- lapply(
        split(vals, rep(seq.int(B), each = D)),
        function(x) sapply(x, function(y) mean(y))
    )
    var_within <- mean(sapply(means_per_boot, function(x) var(x))) # within bootstrap variability
    real_se <- sqrt(
        mean(sapply(vals[seq(1, B * D, by = D)], function(x) var(x) / n)) +
            var_within
    )

    # real_se should be similar to the se estimate from the bmlmi pooling method
    # (exact equality is not proven)

    pooled_res <- pool(results_bmlmi)

    expect_results(pooled_res, real_mu = real_mu, real_se = real_se)
    expect_true(sd / sqrt(n) < pooled_res$pars$p1$se)
})

test_that("Can recover known jackknife with  H0 < 0 & H0 > 0", {
    jest <- c(7, 3, 4, 5, 3, 3, 9)

    jest_r <- jest[-1]
    jest_m <- mean(jest_r)

    n <- length(jest_r)
    jest_se <- sqrt((sum((jest_r - jest_m)^2) * ((n - 1) / n)))

    expected <- list(
        est = 7,
        ci = 7 + c(-Inf, 1) * qnorm(0.9) * jest_se,
        se = jest_se,
        pvalue = pnorm(7, sd = jest_se, lower.tail = TRUE)
    )
    observed <- pool_internal.jackknife(
        list(est = jest),
        conf.level = 0.90,
        alternative = "less"
    )
    expect_equal(observed, expected)

    observed <- pool_internal.jackknife(
        list(est = jest),
        conf.level = 0.90,
        alternative = "greater"
    )
    expected <- list(
        est = 7,
        ci = 7 + c(-1, Inf) * qnorm(0.9) * jest_se,
        se = jest_se,
        pvalue = pnorm(7, sd = jest_se, lower.tail = FALSE)
    )
    expect_equal(observed, expected)

    observed <- pool_internal.jackknife(
        list(est = jest),
        conf.level = 0.90,
        alternative = "two.sided"
    )
    expected <- list(
        est = 7,
        ci = 7 + c(-1, 1) * qnorm(0.95) * jest_se,
        se = jest_se,
        pvalue = pnorm(7, sd = jest_se, lower.tail = FALSE) * 2
    )
    expect_equal(observed, expected)
})


test_that("Can recover known values using bootstrap percentiles", {
    best <- c(1, -1, -2, 3, 2, 1, -4, 3, 2)

    x <- quantile(best[-1], 0.1, type = 6)[[1]]
    pval <- pval_percentile(best[-1])[1]
    names(pval) <- NULL
    expected <- list(
        est = best[1],
        ci = c(x, Inf),
        se = NA,
        pvalue = pval
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "greater",
        type = "percentile"
    )
    expect_equal(observed, expected)

    x <- quantile(best[-1], 0.9, type = 6)[[1]]
    pval <- pval_percentile(best[-1])[2]
    names(pval) <- NULL
    expected <- list(
        est = best[1],
        ci = c(-Inf, x),
        se = NA,
        pvalue = pval
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "less",
        type = "percentile"
    )
    expect_equal(observed, expected)

    x1 <- quantile(best[-1], 0.10, type = 6)[[1]]
    x2 <- quantile(best[-1], 0.90, type = 6)[[1]]
    pval <- pval_percentile(best[-1])
    names(pval) <- NULL
    expected <- list(
        est = best[1],
        ci = c(x1, x2),
        se = NA,
        pvalue = min(pval) * 2
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.80,
        alternative = "two.sided",
        type = "percentile"
    )
    expect_equal(observed, expected)
})


test_that("Results of bootstrap percentiles when n_samples = 0 or 1", {
    best <- c(1)
    expected <- list(
        est = best[1],
        ci = c(NA, NA),
        se = NA,
        pvalue = NA
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "greater",
        type = "percentile"
    )
    expect_equal(observed, expected)

    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "less",
        type = "percentile"
    )
    expect_equal(observed, expected)

    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.80,
        alternative = "two.sided",
        type = "percentile"
    )
    expect_equal(observed, expected)

    best <- c(1, 3)
    expected <- list(
        est = best[1],
        ci = c(3, Inf),
        se = NA,
        pvalue = 0
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "greater",
        type = "percentile"
    )
    expect_equal(observed, expected)

    expected <- list(
        est = best[1],
        ci = c(-Inf, 3),
        se = NA,
        pvalue = 1
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "less",
        type = "percentile"
    )
    expect_equal(observed, expected)

    expected <- list(
        est = best[1],
        ci = c(3, 3),
        se = NA,
        pvalue = 0
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.80,
        alternative = "two.sided",
        type = "percentile"
    )
    expect_equal(observed, expected)
})

test_that("Bootstrap percentile does not return two-sided p-value larger than 1 when number of positive and negative estimates is equal", {
    best <- c(1, -1, -2, 3, 2, 1, -4, -3, 2)

    x1 <- quantile(best[-1], 0.10, type = 6)[[1]]
    x2 <- quantile(best[-1], 0.90, type = 6)[[1]]
    expected <- list(
        est = best[1],
        ci = c(x1, x2),
        se = NA,
        pvalue = 1
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.80,
        alternative = "two.sided",
        type = "percentile"
    )
    expect_equal(observed, expected)
})


test_that("Can recover known values using bootstrap Normal", {
    best <- c(1, -1, -2, 3, 2, 1, -4, 3, 2)
    se <- sd(best[-1])

    expected <- list(
        est = best[1],
        ci = best[1] + c(-1, 1) * qnorm(0.96) * se,
        se = se,
        pvalue = pnorm(best[1], sd = se, lower.tail = FALSE) * 2
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.92,
        alternative = "two.sided",
        type = "normal"
    )
    expect_equal(observed, expected)

    expected <- list(
        est = best[1],
        ci = best[1] + c(-Inf, 1) * qnorm(0.92) * se,
        se = se,
        pvalue = pnorm(best[1], sd = se, lower.tail = TRUE)
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.92,
        alternative = "less",
        type = "normal"
    )
    expect_equal(observed, expected)

    expected <- list(
        est = best[1],
        ci = best[1] + c(-1, Inf) * qnorm(0.92) * se,
        se = se,
        pvalue = pnorm(best[1], sd = se, lower.tail = FALSE)
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.92,
        alternative = "greater",
        type = "normal"
    )
    expect_equal(observed, expected)
})


test_that("Results of bootstrap Normal when n_samples = 0 or 1", {
    best <- c(1)
    expected <- list(
        est = best[1],
        ci = as.numeric(c(NA, NA)),
        se = as.numeric(NA),
        pvalue = as.numeric(NA)
    )
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "greater",
        type = "normal"
    )
    observed <- lapply(observed, as.numeric)
    expect_equal(observed, expected)

    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "less",
        type = "normal"
    )
    observed <- lapply(observed, as.numeric)
    expect_equal(observed, expected)

    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.80,
        alternative = "two.sided",
        type = "normal"
    )
    observed <- lapply(observed, as.numeric)
    expect_equal(observed, expected)

    best <- c(1, 3)
    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "greater",
        type = "normal"
    )
    observed <- lapply(observed, as.numeric)
    expect_equal(observed, expected)

    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.90,
        alternative = "less",
        type = "normal"
    )
    observed <- lapply(observed, as.numeric)
    expect_equal(observed, expected)

    observed <- pool_internal.bootstrap(
        list(est = best),
        conf.level = 0.80,
        alternative = "two.sided",
        type = "normal"
    )
    observed <- lapply(observed, as.numeric)
    expect_equal(observed, expected)
})


test_that("condmean doesn't use first element in CI", {
    mu <- 5
    sd <- 10
    n <- 200

    runanalysis <- function(x) {
        list("p1" = list(est = mean(x)))
    }

    set.seed(2040)
    x <- as_analysis(
        method = method_condmean(n_samples = 50),
        results = replicate(
            n = 51,
            runanalysis(rnorm(n, mu, sd)),
            simplify = FALSE
        )
    )

    pooled_1 <- pool(x)
    expect_equal(pooled_1$pars$p1$est, x$results[[1]]$p1$est)

    x$results[[1]]$p1$est <- 9999

    pooled_2 <- pool(x)
    expect_equal(pooled_2$pars$p1$est, x$results[[1]]$p1$est)

    pooled_1$pars$p1$est <- NULL
    pooled_2$pars$p1$est <- NULL
    expect_equal(pooled_1, pooled_2)
})

test_that("mcse works as expected", {
    dat <- simulate_test_data(100) |>
        as_tibble() |>
        mutate(outcome = if_else(rbinom(n(), 1, 0.2) == 1, NA_real_, outcome))

    dat <- expand_locf(
        dat,
        id = levels(dat$id),
        visit = levels(dat$visit),
        vars = c("age", "group", "sex"),
        group = c("id"),
        order = c("id", "visit")
    )

    dat_ice <- dat |>
        arrange(id, visit) |>
        dplyr::filter(is.na(outcome)) |>
        group_by(id) |>
        slice(1) |>
        ungroup() |>
        select(id, visit) |>
        mutate(strategy = "JR")

    vars <- set_vars(
        outcome = "outcome",
        visit = "visit",
        subjid = "id",
        group = "group",
        covariates = c("sex*age", "visit*group")
    )

    method <- method_approxbayes(
        n_samples = 10
    )

    set.seed(987)
    drawObj <- draws(
        data = dplyr::group_by(dat, id),
        data_ice = dplyr::group_by(dat_ice, id),
        vars = vars,
        method = method,
        quiet = TRUE
    )

    imputeObj <- impute(drawObj, references = c("A" = "A", "B" = "A"))

    vars2 <- vars
    vars2$covariates <- c("sex*age")
    anaObj <- analyse(imputeObj, vars = vars2)
    poolObj <- pool(anaObj)

    result <- mcse(poolObj, anaObj)

    expect_true(is.list(result))

    result_df <- expect_silent(as.data.frame(result))

    expect_true(is.data.frame(result_df))
    expect_true(nrow(result_df) == length(poolObj$pars))

    # Snapshot tests can be flakey from minor changes in dependencies
    skip_if_not(is_core_test())
    expect_snapshot(print(result), cran = TRUE)
})

test_that("mcse honours the pooled reporting transformation", {
    analysis <- as_analysis(
        results = list(
            list(p1 = list(est = log(2), se = 0.20, df = Inf)),
            list(p1 = list(est = log(3), se = 0.25, df = Inf)),
            list(p1 = list(est = log(4), se = 0.30, df = Inf))
        ),
        method = method_bayes(n_samples = 3),
        transform = use_transform(exp(x))
    )
    pooled <- pool(analysis)
    observed <- mcse(pooled, analysis)
    original_jackknife <- lapply(
        seq_len(pooled$N),
        mcse_jackknife,
        results = analysis,
        conf.level = pooled$conf.level,
        alternative = pooled$alternative
    )
    expected <- mcse_combine_all_pars(lapply(
        original_jackknife,
        transform_pooled_pars,
        transform = analysis$transform
    ))

    expect_equal(observed$transformed_pars, expected)
    expect_equal(
        as.data.frame(observed),
        as_data_frame_internal(observed, expected)
    )
    expect_equal(
        as.data.frame(observed, scale = "original"),
        as_data_frame_internal(observed)
    )
    expect_output(
        print(observed),
        "transformed to the exp(x) scale",
        fixed = TRUE
    )
    observed$transform$scale <- "rate"
    expect_output(print(observed), "transformed to the rate scale")
    expect_false(any(grepl(
        "transformed to",
        capture.output(print(observed, scale = "original"))
    )))
})
