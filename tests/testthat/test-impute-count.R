suppressPackageStartupMessages({
    library(testthat)
})


make_count_draws <- function(strategy = "JR", phi = 0.5) {
    dat <- data.frame(
        id = factor(
            rep(c("control", "active"), each = 3),
            levels = c("control", "active")
        ),
        period = factor(rep(1:3, 2)),
        duration = c(1, 1, 1, 1, 1, 1),
        outcome = c(2, 3, NA, 1, 2, NA),
        group = factor(
            rep(c("Control", "Active"), each = 3),
            levels = c("Control", "Active")
        )
    )
    vars <- set_vars(
        subjid = "id",
        period = "period",
        duration = "duration",
        outcome = "outcome",
        group = "group"
    )
    longdata <- longDataConstructor$new(dat, vars)
    longdata$set_strategies(data.frame(
        id = "active",
        strategy = strategy
    ))

    sample <- sample_single_count(
        ids = longdata$ids,
        beta = c(log(2), log(2)),
        phi = phi
    )
    result <- as_draws(
        method = method_bayes(n_samples = 1),
        samples = sample_list(sample),
        data = longdata,
        formula = longdata$formula,
        n_failures = 0,
        initialisation = "random"
    )
    class(result) <- c("draws_count", class(result))
    result
}


test_that("count draws print endpoint-specific settings", {
    result <- make_count_draws()

    output <- capture.output(returned <- print(result))

    expect_identical(returned, result)
    expect_true(any(
        output == "Model Formula: outcome ~ 1 + group + offset(log(duration))"
    ))
    expect_true(any(output == "Endpoint Type: count"))
    expect_true(any(output == "Imputation Type: random"))
    expect_true(any(output == "    same_cov: TRUE"))
    expect_false(any(grepl("covariance:", output, fixed = TRUE)))
    expect_false(any(grepl("prior_cov:", output, fixed = TRUE)))
    expect_true(any(output == "    init: random (auto)"))
})


test_that("count draws print the log of the configured duration as an offset", {
    result <- make_count_draws()
    result$data$vars$duration <- "Length"
    result$formula <- Observed_Count ~ 1 +
        TreatLab +
        TreatLab * OnOff +
        BaseCount
    original_formula <- result$formula

    output <- capture.output(print(result))

    expect_true(any(
        output ==
            paste0(
                "Model Formula: Observed_Count ~ 1 + TreatLab + TreatLab * OnOff + ",
                "BaseCount + offset(log(Length))"
            )
    ))
    expect_identical(result$formula, original_formula)

    continuous_output <- capture.output(print.draws(result))
    expect_true(any(
        continuous_output ==
            paste0(
                "Model Formula: Observed_Count ~ 1 + TreatLab + TreatLab * OnOff + ",
                "BaseCount"
            )
    ))
})


test_that("count imputations print patients with positive duration by period", {
    draws <- make_count_draws()
    period_two_active <-
        draws$data$data$id == "active" & draws$data$data$period == "2"
    period_three_active <-
        draws$data$data$id == "active" & draws$data$data$period == "3"
    draws$data$data$duration[period_two_active] <- 0
    draws$data$data$outcome[period_two_active] <- NA
    draws$data$data$duration[period_three_active] <- 0
    draws$data$values$active[2] <- NA
    draws$data$is_missing$active[2] <- TRUE

    result <- impute(
        draws,
        c("Control" = "Control", "Active" = "Control")
    )
    output <- capture.output(returned <- print(result))

    expect_identical(returned, result)
    expect_true(any(output == "Endpoint Type: count"))
    expect_true(any(
        output == "Number of Patients with Positive Duration by Period:"
    ))
    expect_true(any(output == "    1: 2"))
    expect_true(any(output == "    2: 1"))
    expect_true(any(output == "    3: 1"))
    expect_false(any(grepl("Fraction of Missing Data", output, fixed = TRUE)))
})


test_that("count imputation samples the conditional negative binomial", {
    draws <- make_count_draws("JR")
    references <- c("Control" = "Control", "Active" = "Control")

    set.seed(731)
    expected <- stats::rnbinom(
        n = 2,
        size = c(2 + 5, 2 + 3),
        prob = c(
            (2 + 4) / (2 + 4 + 2),
            (2 + 8) / (2 + 8 + 2)
        )
    )
    set.seed(731)
    result <- impute(draws, references)
    completed <- extract_imputed_dfs(result)[[1]]

    expect_s3_class(result, "imputation_count")
    expect_equal(
        completed$outcome[completed$period == "3"],
        expected,
        tolerance = 0
    )
    expect_true(all(completed$outcome == trunc(completed$outcome)))
})


test_that("count imputation sequentially conditions multiple missing cells", {
    prepared <- list(
        id = rep(c("control", "active"), each = 4),
        subject_ids = c("control", "active"),
        subject_index = rep(1:2, each = 4),
        period = rep(as.character(1:4), 2),
        period_index = rep(1:4, 2),
        duration = rep(1, 8),
        outcome = c(2, 3, NA, NA, 1, 2, NA, NA),
        is_missing = rep(c(FALSE, FALSE, TRUE, TRUE), 2),
        own_group = rep(c("Control", "Active"), each = 4),
        reference_group = rep("Control", 8),
        strategy = rep("JR", 8),
        design_observed = cbind(
            intercept = 1,
            active = rep(c(0, 1), each = 4)
        ),
        design_missing = cbind(
            intercept = rep(1, 8),
            active = rep(0, 8)
        )
    )
    sample <- sample_single_count(
        ids = prepared$subject_ids,
        beta = c(log(2), log(2)),
        phi = 0.5
    )

    set.seed(840)
    expected <- numeric(8)
    for (subject in 1:2) {
        rows <- (subject - 1) * 4 + 3:4
        size <- 2 + c(5, 3)[subject]
        mass <- 2 + c(4, 8)[subject]
        for (row in rows) {
            expected[row] <- stats::rnbinom(
                1,
                size = size,
                prob = mass / (mass + 2)
            )
            size <- size + expected[row]
            mass <- mass + 2
        }
    }
    set.seed(840)
    actual <- sample_count_outcomes(prepared, sample)

    expect_identical(actual, expected)
})


test_that("count imputation requires missing cells in period order", {
    draws <- make_count_draws("MAR")
    prepared <- prepare_count_imputation_data(
        data = draws$data,
        references = add_class(
            c("Control" = "Control", "Active" = "Active"),
            "references"
        ),
        strategy_by_id = unlist(draws$data$strategies)
    )
    active_rows <- which(prepared$id == "active")
    prepared$is_missing[active_rows[2]] <- TRUE
    prepared$outcome[active_rows[2]] <- NA
    prepared$period_index[active_rows[2:3]] <- c(3, 2)

    expect_error(
        sample_count_outcomes(prepared, draws$samples[[1]]),
        "missing cells must be ordered by period"
    )
})


test_that("CR uses reference means for the conditioning periods", {
    draws <- make_count_draws("CR")
    references <- c("Control" = "Control", "Active" = "Control")
    prepared <- prepare_count_imputation_data(
        data = draws$data,
        references = add_class(references, "references"),
        strategy_by_id = unlist(draws$data$strategies)
    )

    set.seed(902)
    expected <- stats::rnbinom(
        n = 2,
        size = c(2 + 5, 2 + 3),
        prob = c(
            (2 + 4) / (2 + 4 + 2),
            (2 + 4) / (2 + 4 + 2)
        )
    )
    set.seed(902)
    actual <- sample_count_outcomes(prepared, draws$samples[[1]])

    expect_equal(actual[prepared$period == "3"], expected)
})


test_that("MAR uses the subject arm dispersion parameter", {
    draws <- make_count_draws(
        strategy = "MAR",
        phi = c("Control" = 0.5, "Active" = 0.1)
    )

    set.seed(903)
    expected <- stats::rnbinom(
        n = 2,
        size = c(2 + 5, 10 + 3),
        prob = c(
            (2 + 4) / (2 + 4 + 2),
            (10 + 8) / (10 + 8 + 4)
        )
    )
    set.seed(903)
    actual <- impute(draws)
    completed <- extract_imputed_dfs(actual)[[1]]

    expect_equal(completed$outcome[completed$period == "3"], expected)
})


test_that("JR and CR use the mapped reference arm dispersion parameter", {
    references <- c("Control" = "Control", "Active" = "Control")
    group_phi <- c("Control" = 0.5, "Active" = 0.1)

    for (strategy in c("JR", "CR")) {
        draws <- make_count_draws(strategy = strategy, phi = group_phi)
        prepared <- prepare_count_imputation_data(
            data = draws$data,
            references = add_class(references, "references"),
            strategy_by_id = unlist(draws$data$strategies)
        )

        observed_mu_active <- ife(strategy == "CR", 4, 8)
        set.seed(5)
        expected <- stats::rnbinom(
            n = 2,
            size = c(2 + 5, 2 + 3),
            prob = c(
                (2 + 4) / (2 + 4 + 2),
                (2 + observed_mu_active) /
                    (2 + observed_mu_active + 2)
            )
        )
        set.seed(5)
        actual <- sample_count_outcomes(prepared, draws$samples[[1]])

        expect_equal(actual[prepared$period == "3"], expected)
    }
})


test_that("count rate multiplier adjusts only selected subjects and periods", {
    draws <- make_count_draws(strategy = "MAR", phi = 0.5)
    updated_strategy <- data.frame(
        id = "active",
        strategy = "DOUBLE_RATE"
    )
    strategies <- get_count_strategies(
        DOUBLE_RATE = count_strategy(
            base = "MAR",
            rate_multiplier = 2,
            period = "3"
        )
    )

    set.seed(904)
    expected <- stats::rnbinom(
        n = 2,
        size = c(2 + 5, 2 + 3),
        prob = c(
            (2 + 4) / (2 + 4 + 2),
            (2 + 8) / (2 + 8 + 2 * 4)
        )
    )
    set.seed(904)
    actual <- impute(
        draws,
        update_strategy = updated_strategy,
        strategies = strategies
    )
    completed <- extract_imputed_dfs(actual)[[1]]

    expect_equal(completed$outcome[completed$period == "3"], expected)
    expect_identical(draws$data$strategies$active, "MAR")
    expect_identical(actual$data$strategies$active, "DOUBLE_RATE")
    expect_s3_class(
        actual$count_strategies$DOUBLE_RATE,
        "count_strategy"
    )
})


test_that("count imputation remains exact near the Poisson limit", {
    # One subject: one observed cell (1 event, mean 0.1) and one missing cell
    # (mean 0.1). With dispersion at the Stan lower bound the conditional
    # distribution is Poisson(0.1); the former prob parameterisation rounded
    # to prob = 1 here and returned only zeros.
    prepared <- list(
        id = c("a", "a"),
        subject_ids = "a",
        subject_index = c(1L, 1L),
        period_index = 1:2,
        duration = c(1, 1),
        outcome = c(1, NA),
        is_missing = c(FALSE, TRUE),
        own_group = c("A", "A"),
        reference_group = c("A", "A"),
        strategy = c("MAR", "MAR"),
        design_observed = matrix(1, 2, 1),
        design_missing = matrix(1, 2, 1)
    )
    sample <- sample_single_count(
        ids = c("a", "b"),
        beta = log(0.1),
        phi = 2 * .Machine$double.eps
    )

    set.seed(4040)
    imputed <- replicate(4000, sample_count_outcomes(prepared, sample)[2])

    # Poisson(0.1): mean 0.1, P(Y > 0) = 0.095; 4000 draws give SE 0.005.
    # Explicit bounds: expect_equal() compares absolutely for targets below
    # its tolerance, which would accept the former all-zero draws.
    expect_lt(abs(mean(imputed) - 0.1), 0.02)
    expect_lt(abs(mean(imputed > 0) - (-expm1(-0.1))), 0.02)
})


test_that("SAS lambda fixed rate divides by the posterior dispersion draw", {
    draws <- make_count_draws(strategy = "MAR", phi = 0.5)
    updated_strategy <- data.frame(
        id = "active",
        strategy = "FIXED_LAMBDA"
    )
    strategies <- get_count_strategies(
        FIXED_LAMBDA = count_strategy(
            base = "MAR",
            fixed_rate = 0.25,
            fixed_rate_scale = "lambda",
            period = "3"
        )
    )

    set.seed(905)
    expected <- stats::rnbinom(
        n = 2,
        size = c(2 + 5, 2 + 3),
        prob = c(
            (2 + 4) / (2 + 4 + 2),
            (2 + 8) / (2 + 8 + 0.25 / 0.5)
        )
    )
    set.seed(905)
    actual <- impute(
        draws,
        update_strategy = updated_strategy,
        strategies = strategies
    )
    completed <- extract_imputed_dfs(actual)[[1]]

    expect_equal(completed$outcome[completed$period == "3"], expected)
})


test_that("default fixed rate is a marginal rate independent of dispersion", {
    strategies <- get_count_strategies(
        FIXED_RATE = count_strategy(
            base = "MAR",
            fixed_rate = 0.25,
            period = "3"
        )
    )
    updated_strategy <- data.frame(id = "active", strategy = "FIXED_RATE")

    # The active subject observed 3 events with model-based mean 8; its missing
    # cell has exposure 1 and fixed mean 0.25 for every dispersion value.
    for (phi in c(0.5, 2, 1e-12)) {
        draws <- make_count_draws(strategy = "MAR", phi = phi)
        set.seed(906)
        expected <- stats::rnbinom(
            n = 2,
            size = c(1 / phi + 5, 1 / phi + 3),
            mu = c(
                (1 / phi + 5) * 2 / (1 / phi + 4),
                (1 / phi + 3) * 0.25 / (1 / phi + 8)
            )
        )
        set.seed(906)
        actual <- impute(
            draws,
            update_strategy = updated_strategy,
            strategies = strategies
        )
        completed <- extract_imputed_dfs(actual)[[1]]
        expect_equal(completed$outcome[completed$period == "3"], expected)
    }
})


test_that("SAS lambda fixed rate warns near the Poisson limit", {
    draws <- make_count_draws(strategy = "MAR", phi = 1e-12)
    updated_strategy <- data.frame(id = "active", strategy = "FIXED")
    sas <- get_count_strategies(
        FIXED = count_strategy(
            fixed_rate = 0.25,
            fixed_rate_scale = "lambda",
            period = "3"
        )
    )
    rate <- get_count_strategies(
        FIXED = count_strategy(fixed_rate = 0.25, period = "3")
    )

    expect_warning(
        impute(draws, update_strategy = updated_strategy, strategies = sas),
        "lambda"
    )
    expect_silent(
        impute(draws, update_strategy = updated_strategy, strategies = rate)
    )
})


test_that("controlled count strategy inputs are validated", {
    expect_error(
        count_strategy(rate_multiplier = -1),
        "Invalid"
    )
    expect_error(
        count_strategy(
            rate_multiplier = 2,
            fixed_rate = 0.1
        ),
        "Only one"
    )
    expect_error(
        count_strategy(fixed_rate_scale = "lambda"),
        "only be specified together with `fixed_rate`"
    )
    expect_error(
        count_strategy(fixed_rate = 0.1, fixed_rate_scale = "invalid"),
        "should be one of"
    )
    expect_identical(count_strategy(fixed_rate = 0.1)$fixed_rate_scale, "rate")
    expect_identical(
        count_strategy(
            fixed_rate = 0.1,
            fixed_rate_scale = "lambda"
        )$fixed_rate_scale,
        "lambda"
    )
    expect_error(
        get_count_strategies(count_strategy()),
        "must be named"
    )
})

test_that("controlled count strategy periods must occur in the data", {
    draws <- make_count_draws(strategy = "MAR")
    strategies <- get_count_strategies(
        INVALID_PERIOD = count_strategy(
            base = "MAR",
            rate_multiplier = 2,
            period = "99"
        )
    )

    expect_error(
        impute(
            draws,
            update_strategy = data.frame(
                id = "active",
                strategy = "INVALID_PERIOD"
            ),
            strategies = strategies
        ),
        "Count strategy periods not found in the data: 99"
    )
})

test_that("group-specific dispersion draws must be named", {
    expect_error(
        sample_single_count(
            ids = c("control", "active"),
            beta = c(0, 0),
            phi = c(0.5, 0.1)
        )
    )
})


test_that("zero-duration missing count cells are completed with zero", {
    draws <- make_count_draws("JR")
    period_two_active <-
        draws$data$data$id == "active" & draws$data$data$period == "2"
    draws$data$data$duration[period_two_active] <- 0
    draws$data$data$outcome[period_two_active] <- NA
    draws$data$values$active[2] <- NA
    draws$data$is_missing$active[2] <- TRUE

    result <- impute(
        draws,
        c("Control" = "Control", "Active" = "Control")
    )
    completed <- extract_imputed_dfs(result)[[1]]

    expect_equal(completed$outcome[completed$duration == 0], 0)
})


test_that("count imputation validates references and supported strategies", {
    expect_error(
        impute(make_count_draws("JR")),
        "specify the references"
    )
    expect_error(
        impute(
            make_count_draws("CIR"),
            c("Control" = "Control", "Active" = "Control")
        ),
        "currently support"
    )
})


test_that("count imputation rejects strategy functions other than the built-ins", {
    references <- c("Control" = "Control", "Active" = "Control")
    custom <- function(pars_group, pars_ref, index_mar) pars_group

    expect_s3_class(
        impute(
            make_count_draws("JR"),
            references,
            strategies = getStrategies()
        ),
        "imputation_count"
    )
    expect_error(
        impute(
            make_count_draws("JR"),
            references,
            strategies = getStrategies(JR = custom)
        ),
        "strategy function `JR`.*count_strategy"
    )
    expect_error(
        impute(
            make_count_draws("CIR"),
            references,
            strategies = getStrategies()
        ),
        "strategy function `CIR`.*count_strategy"
    )
    expect_error(
        impute(
            make_count_draws("MYS"),
            references,
            strategies = getStrategies(MYS = custom)
        ),
        "strategy function `MYS`.*count_strategy"
    )
})


test_that("non-MAR count strategies retain all observed draw-model cells", {
    draws <- make_count_draws("CR")
    actual <- extract_data_mnar_as_na(draws$data)

    expect_equal(nrow(actual), 6)
    expect_false(anyNA(actual$outcome[actual$period %in% c("1", "2")]))
})


test_that("count reference designs keep the coding of the treatment factor", {
    dat <- data.frame(
        id = factor(rep(c("a", "b"), each = 2)),
        period = factor(rep(1:2, 2)),
        duration = 1,
        outcome = c(1, NA, 1, NA),
        group = factor(rep(c("A", "B"), each = 2))
    )
    vars <- set_vars(
        subjid = "id",
        period = "period",
        duration = "duration",
        outcome = "outcome",
        group = "group"
    )
    sum_coded <- dat$group
    stats::contrasts(sum_coded) <- stats::contr.sum(2)
    for (group in list(sum_coded, factor(dat$group, ordered = TRUE))) {
        dat$group <- group
        longdata <- longDataConstructor$new(dat, vars)
        fit_design <- as.matrix(
            as_model_df(longdata$data, longdata$formula)[, -1, drop = FALSE]
        )

        # Identity mapping: the reference design equals the fitted design
        identity <- prepare_count_imputation_data(
            longdata,
            c(A = "A", B = "B"),
            c(a = "JR", b = "JR")
        )
        expect_equal(unname(identity$design_missing), unname(fit_design))

        # Mapping B to A: subject b's missing cell is coded like arm A
        mapped <- prepare_count_imputation_data(
            longdata,
            c(A = "A", B = "A"),
            c(a = "JR", b = "JR")
        )
        expect_equal(
            unname(mapped$design_missing[4, ]),
            unname(fit_design[1, ])
        )
    }
})


test_that("additive count deltas are rejected at all entry points", {
    error <- paste0(
        "Additive delta adjustments are not supported for count outcomes.*",
        "count_strategy"
    )
    fun <- function(data) {
        list(total = list(est = sum(data$outcome), se = 1, df = Inf))
    }
    for (phi in c(0.1, 0.5)) {
        draws <- make_count_draws(strategy = "MAR", phi = phi)
        obj <- impute(draws)
        for (input in list(draws, obj)) {
            expect_error(delta_template(input), error)
            expect_error(delta_template(input, delta = c(0, 0, 1)), error)
            expect_error(get_delta_template(input), error)
        }
        # Reject even empty, zero-valued or malformed plans before processing them.
        plan <- data.frame(id = "active", period = "3", delta = 1)
        for (delta in list(
            plan,
            transform(plan, delta = 0),
            plan[FALSE, ],
            data.frame()
        )) {
            expect_error(analyse(obj, fun, delta = delta), error)
            expect_error(
                analyse(obj, fun, delta = delta, .validate = FALSE),
                error
            )
            expect_error(extract_imputed_dfs(obj, delta = delta), error)
            expect_error(
                extract_imputed_dfs(obj, index = integer(), delta = delta),
                error
            )
            expect_error(
                extract_imputed_df(obj$imputations[[1]], obj$data, delta),
                error
            )
        }
        expect_no_error(analyse(obj, fun, delta = NULL))
        expect_no_error(extract_imputed_dfs(obj, delta = NULL))
    }
})
