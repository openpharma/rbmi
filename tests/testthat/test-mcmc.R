suppressPackageStartupMessages({
    library(dplyr)
    library(testthat)
    library(tibble)
})


get_mcmc_sim_dat <- function(n, mcoefs, sigma) {
    nv <- ncol(sigma)
    covars <- tibble::tibble(
        id = paste0("P", seq_len(n)),
        age = rnorm(n),
        group = factor(
            sample(c("A", "B"), size = n, replace = TRUE),
            levels = c("A", "B")
        ),
        sex = factor(
            sample(c("M", "F"), size = n, replace = TRUE),
            levels = c("M", "F")
        )
    )

    dat <- mvtnorm::rmvnorm(n, sigma = sigma) |>
        set_col_names(paste0("visit_", 1:nv)) |>
        dplyr::as_tibble() |>
        dplyr::mutate(id = paste0("P", seq_len(n))) |>
        tidyr::gather("visit", "outcome", -id) |>
        dplyr::mutate(visit = factor(visit)) |>
        dplyr::arrange(id, visit) |>
        dplyr::left_join(covars, by = "id") |>
        dplyr::mutate(
            outcome = outcome +
                mcoefs[["int"]] +
                mcoefs[["age"]] * age +
                mcoefs[["sex"]] * f2n(sex) +
                mcoefs[["trtslope"]] * f2n(group) * as.numeric(visit)
        ) |>
        dplyr::mutate(id = as.factor(id))

    return(dat)
}

get_within <- function(x, real) {
    x2 <- matrix(unlist(as.list(x)), nrow = length(x), byrow = TRUE)
    colnames(x2) <- sprintf("B%02d", seq_len(ncol(x2)))

    as_tibble(x2) |>
        tidyr::gather(var, val) |>
        group_by(var) |>
        summarise(
            lci = quantile(val, 0.0025),
            uci = quantile(val, 0.9975)
        ) |>
        mutate(real = real) |>
        mutate(inside = real >= lci & real <= uci)
}

get_shared_sigma_draws <- function(samples) {
    lapply(samples, function(sample_sigma) sample_sigma[[1]])
}

test_extract_draws <- function(draws_extracted, same_cov, n_groups, n_visits) {
    expect_type(draws_extracted, "list")
    expect_length(draws_extracted, 2)
    expect_true(all(names(draws_extracted) %in% c("beta", "sigma")))

    if (same_cov) {
        expect_true(all(sapply(draws_extracted$sigma, function(x) {
            length(x) == 1
        })))
    } else {
        expect_true(all(sapply(draws_extracted$sigma, function(x) {
            length(x) == n_groups
        })))
    }

    expect_true(all(sapply(draws_extracted$sigma, function(x) {
        sapply(x, function(y) dim(y) == c(n_visits, n_visits))
    })))
}

test_that("adjust_dimensions works with same covariance and matrix parameter", {
    result <- adjust_dimensions(
        same_cov = TRUE,
        param_list = list(
            matrix(1:4, 2, 2),
            matrix(5:8, 2, 2)
        )
    )
    expected <- list(matrix(1:4, 2, 2))
    expect_equal(result, expected)
})

test_that("adjust_dimensions works with same covariance and scalar parameter", {
    result <- adjust_dimensions(
        same_cov = TRUE,
        param_list = list(1, 2)
    )
    expected <- array(1, dim = 1)
    expect_equal(result, expected)
})

test_that("adjust_dimensions works with same covariance and numeric parameter", {
    result <- adjust_dimensions(
        same_cov = TRUE,
        param_list = list(1:3, 4:6)
    )
    expected <- list(1:3)
    expect_equal(result, expected)
})

test_that("adjust_dimensions works with different covariance and matrix parameter", {
    result <- adjust_dimensions(
        same_cov = FALSE,
        param_list = list(
            matrix(1:4, 2, 2),
            matrix(2:5, 2, 2)
        )
    )
    expected <- list(
        # Unchanged.
        matrix(1:4, 2, 2),
        matrix(2:5, 2, 2)
    )
    expect_equal(result, expected)
})

test_that("adjust_dimensions works with different covariance and scalar parameter", {
    result <- adjust_dimensions(
        same_cov = FALSE,
        param_list = list(1, 2)
    )
    expected <- array(c(1, 2), dim = 2)
    expect_equal(result, expected)
})

test_that("adjust_dimensions works with different covariance and numeric parameter", {
    result <- adjust_dimensions(
        same_cov = FALSE,
        param_list = list(1:3, 4:6)
    )
    # Unchanged.
    expected <- list(1:3, 4:6)
    expect_equal(result, expected)
})

test_that("split_dim creates a list from an array as expected", {
    mat <- rbind(c(1, 0.2), c(0.2, 1))
    a <- array(data = NA, dim = c(3, 2, 2))
    for (i in seq_len(dim(a)[1])) {
        a[i, , ] <- mat + i - 1
    }

    actual_res <- split_dim(a, 1)
    expected_res <- list(mat, mat + 1, mat + 2)
    expect_equal(actual_res, expected_res)
})


test_that("get_ESS excludes lp__ from the saved parameters", {
    methods::setClass("stanfit_ess_test", slots = c(sim = "list"))
    methods::setMethod(
        "summary",
        "stanfit_ess_test",
        function(object, pars) {
            expect_identical(pars, c("beta", "sigma"))
            list(summary = cbind(n_eff = c(beta = 100, sigma = 200)))
        }
    )
    withr::defer(methods::removeMethod("summary", "stanfit_ess_test"))
    stan_fit <- methods::new(
        "stanfit_ess_test",
        sim = list(pars_oi = c("beta", "lp__", "sigma"))
    )

    ESS <- get_ESS(stan_fit)

    expect_identical(ESS, c(beta = 100, sigma = 200))
})


test_that("check_rhat warns about the worst mixed parameter, including lp__", {
    skip_if_not_installed("rstan")
    set.seed(3)
    n <- 200
    sims <- array(
        rnorm(n * 2 * 3),
        dim = c(n, 2, 3),
        dimnames = list(NULL, NULL, c("beta[1]", "rho[1,1]", "lp__"))
    )
    sims[,, "rho[1,1]"] <- 0.5
    rhat <- get_rhat(sims)
    expect_named(rhat, c("beta[1]", "lp__"))
    expect_true(all(rhat < 1.05))

    registerS3method("as.array", "rhat_test", function(x, ...) x$sims)
    fit <- structure(list(sims = sims), class = "rhat_test")
    expect_equal(check_rhat(fit), rhat)
    # One chain stuck away from the other.
    fit$sims[, 2, "lp__"] <- fit$sims[, 2, "lp__"] + 5
    expect_warning(
        check_rhat(fit),
        "The largest R-hat is [0-9.]+ \\(for `lp__`\\), above 1.05"
    )
})


test_that("HMC diagnostics report low and unavailable BFMI", {
    skip_if_not(is_core_test())
    skip_if_not_installed("rstan")
    bfmi <- c(0.5, 0.6)
    divergent <- FALSE
    local_mocked_bindings(
        get_divergent_iterations = function(stan_fit) divergent,
        get_bfmi = function(stan_fit) bfmi,
        get_max_treedepth_iterations = function(stan_fit) c(FALSE, FALSE),
        .package = "rstan"
    )
    collect_warnings <- function() {
        warnings <- character()
        withCallingHandlers(
            check_hmc_diagn(NULL),
            warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        warnings
    }
    unavailable_warning <- "BFMI is unavailable for one or more chains."
    hmc_warning <- "Lack of efficiency in the HMC sampler: please consider increasing the burn-in period."

    expect_identical(check_hmc_diagn(NULL), bfmi)
    for (unavailable in c(NA_real_, NaN, Inf, -Inf)) {
        bfmi <- c(unavailable, 0.2)
        expect_identical(collect_warnings(), unavailable_warning)
    }

    bfmi <- c(0.5, 0.1)
    expect_identical(collect_warnings(), hmc_warning)
    bfmi <- c(NA_real_, 0.1)
    expect_identical(collect_warnings(), c(unavailable_warning, hmc_warning))
    bfmi <- c(NaN, 0.5)
    divergent <- TRUE
    expect_identical(collect_warnings(), c(unavailable_warning, hmc_warning))
})


test_that("diagnostic checks return their results", {
    skip_if_not(is_core_test())
    ess <- c(beta = 100, sigma = 200)
    local_mocked_bindings(get_ESS = function(stan_fit) ess)
    expect_identical(check_ESS(NULL, n_draws = 200), ess)
    expect_warning(
        result <- check_ESS(NULL, n_draws = 1000),
        "Effective Sample Size"
    )
    expect_identical(result, ess)
})


test_that("check_mcmc combines diagnostic results", {
    skip_if_not(is_core_test())
    ess <- c(beta = 100)
    rhat <- c(beta = 1.01)
    bfmi <- c(0.5, 0.6)
    local_mocked_bindings(
        check_ESS = function(stan_fit, n_draws, threshold_low_ess) {
            expect_identical(stan_fit, "fit")
            expect_identical(n_draws, 200)
            expect_identical(threshold_low_ess, 0.3)
            ess
        },
        check_rhat = function(stan_fit) rhat,
        check_hmc_diagn = function(stan_fit) bfmi
    )
    expect_identical(
        check_mcmc("fit", 200, 0.3),
        list(ESS = ess, rhat = rhat, bfmi = bfmi)
    )
})


test_that("count Stan data supports shared and group-specific dispersion", {
    subjid <- factor(rep(c("1", "2"), each = 3))
    period <- rep(as.character(1:3), 2)
    group <- factor(
        rep(c("Control", "Active"), each = 3),
        levels = c("Control", "Active")
    )
    duration <- rep(1, 6)
    outcome <- c(1, 2, NA, 3, 4, 1)
    design <- cbind(intercept = 1, active = as.integer(group == "Active"))

    shared <- prepare_stan_data_count(
        ddat = design,
        subjid = subjid,
        duration = duration,
        outcome = outcome,
        group = group,
        same_cov = TRUE
    )
    separate <- prepare_stan_data_count(
        ddat = design,
        subjid = subjid,
        duration = duration,
        outcome = outcome,
        group = group,
        same_cov = FALSE
    )

    expect_equal(shared$G, 1L)
    expect_equal(shared$group, c(1L, 1L))
    expect_equal(separate$G, 2L)
    expect_equal(separate$group, c(1L, 2L))
    expect_true(validate(shared))
    expect_true(validate(separate))
})


test_that("count Stan data supports ragged observed cells", {
    subjid <- factor(c("1", "1", "1", "2", "2"))
    period <- c("1", "2", "3", "1", "3")
    group <- factor(
        c("Control", "Control", "Control", "Active", "Active"),
        levels = c("Control", "Active")
    )
    duration <- c(2, 2, 1, 3, 2)
    outcome <- c(0, 1, NA, 2, 1)
    design <- cbind(intercept = 1, active = as.integer(group == "Active"))

    actual <- prepare_stan_data_count(
        ddat = design,
        subjid = subjid,
        duration = duration,
        outcome = outcome,
        group = group,
        same_cov = FALSE
    )

    expect_equal(actual$N, 2)
    expect_equal(actual$R, 4)
    expect_equal(actual$subject, c(1L, 1L, 2L, 2L))
    expect_equal(actual$y, c(0L, 1L, 2L, 1L))
    expect_equal(actual$group, c(1L, 2L))
    expect_true(validate(actual))
})


test_that("count Stan data drops subjects without observed positive-duration cells", {
    subjid <- factor(rep(c("1", "2", "3"), each = 2))
    period <- rep(c("1", "2"), 3)
    group <- factor(
        rep(c("Control", "Control", "Active"), each = 2),
        levels = c("Control", "Active")
    )
    duration <- c(1, 1, 1, 1, 0, 0)
    outcome <- c(1, 2, NA, NA, 0, NA)
    # Only Control has observed cells, so a treatment effect is not estimable.
    design <- matrix(1, nrow = 6, ncol = 1, dimnames = list(NULL, "intercept"))

    expect_message(
        actual <- prepare_stan_data_count(
            ddat = design,
            subjid = subjid,
            duration = duration,
            outcome = outcome,
            group = group,
            same_cov = TRUE
        ),
        "Dropping subject\\(s\\).*: `2`, `3`"
    )

    expect_equal(actual$N, 1)
    expect_equal(actual$R, 2)
    expect_equal(actual$subject, c(1L, 1L))
    expect_equal(actual$y, c(1L, 2L))
    expect_equal(actual$group, 1L)
    expect_equal(actual$X, design[1:2, , drop = FALSE])
    expect_true(validate(actual))
})


test_that("count Stan data requires full rank in observed positive-duration cells", {
    subjid <- factor(rep(c("1", "2"), each = 2))
    period <- rep(c("1", "2"), 2)
    group <- factor(rep(c("Control", "Active"), each = 2))
    design <- cbind(intercept = 1, active = as.integer(group == "Active"))

    # The full design has rank two, but Active contributes no likelihood when
    # its outcomes are missing or its exposure is zero.
    for (missing_active in c(TRUE, FALSE)) {
        expect_message(
            expect_error(
                prepare_stan_data_count(
                    ddat = design,
                    subjid = subjid,
                    duration = if (missing_active) rep(1, 4) else c(1, 1, 0, 0),
                    outcome = if (missing_active) {
                        c(1, 2, NA, NA)
                    } else {
                        c(1, 2, 0, 0)
                    },
                    group = group,
                    same_cov = TRUE
                ),
                "The positive-count design matrix must have full column rank"
            ),
            "Dropping subject\\(s\\).*: `2`"
        )
    }
})


test_that("count Stan data requires positive counts for period-specific effects", {
    periods <- list(
        c(1, 2, 1, 2),
        c("1", "2", "1", "2"),
        factor(c("1", "2", "1", "2"))
    )
    outcomes <- list(
        c(1, 0, 2, 0),
        c(1, NA, 2, 0),
        c(0, 0, 0, 0)
    )
    for (period in periods) {
        for (outcome in outcomes) {
            expect_error(
                prepare_stan_data_count(
                    ddat = cbind(
                        intercept = 1,
                        period2 = as.integer(period == "2")
                    ),
                    subjid = c("1", "1", "2", "2"),
                    duration = rep(1, 4),
                    outcome = outcome,
                    group = factor(rep("Control", 4)),
                    same_cov = TRUE
                ),
                "positive-count design matrix.*proper posterior"
            )
        }
    }
})


test_that("count Stan data allows zero-count periods with shared coefficients", {
    actual <- prepare_stan_data_count(
        ddat = matrix(1, nrow = 4, ncol = 1),
        subjid = c("1", "1", "2", "2"),
        duration = rep(1, 4),
        outcome = c(1, 0, 2, 0),
        group = factor(rep("Control", 4)),
        same_cov = TRUE
    )

    expect_equal(actual$y, c(1L, 0L, 2L, 0L))
    expect_true(validate(actual))
})


test_that("count Stan data ignores periods without observed positive-duration cells", {
    periods <- list(
        c(1, 2, 1, 2),
        c("1", "2", "1", "2"),
        factor(c("1", "2", "1", "2"), levels = c("1", "2", "3"))
    )
    for (period in periods) {
        for (missing_period in c(TRUE, FALSE)) {
            actual <- prepare_stan_data_count(
                ddat = matrix(1, nrow = 4, ncol = 1),
                subjid = c("1", "1", "2", "2"),
                duration = if (missing_period) rep(1, 4) else c(1, 0, 1, 0),
                outcome = if (missing_period) {
                    c(1, NA, 2, NA)
                } else {
                    c(1, 0, 2, 0)
                },
                group = factor(rep("Control", 4)),
                same_cov = TRUE
            )

            expect_equal(actual$R, 2)
            expect_equal(actual$y, c(1L, 2L))
            expect_equal(actual$X, matrix(1, nrow = 2, ncol = 1))
            expect_true(validate(actual))
        }
    }
})


test_that("ragged and fixed-period negative-multinomial likelihoods agree", {
    count <- c(2, 3)
    mu <- c(4, 5)
    shape <- 2
    probability <- mu / (shape + sum(mu))

    fixed_period <- lgamma(shape + sum(count)) -
        lgamma(shape) -
        sum(lgamma(count + 1)) +
        sum(count * log(probability)) +
        shape * log1p(-sum(probability))
    ragged <- sum(count * log(mu) - lgamma(count + 1)) +
        lgamma(shape + sum(count)) -
        lgamma(shape) +
        shape * log(shape) -
        (shape + sum(count)) * log(shape + sum(mu))

    expect_equal(ragged, fixed_period, tolerance = 1e-14)
})


test_that("Verbose suppression works", {
    skip_if_not(is_core_test())
    set.seed(301)
    sigma <- as_vcov(c(6, 4, 4), c(0.5, 0.2, 0.3))
    dat <- get_sim_data(50, sigma)

    dat_ice <- dat |>
        group_by(id) |>
        arrange(desc(visit)) |>
        slice(1) |>
        ungroup() |>
        mutate(strategy = "MAR")

    vars <- set_vars(
        visit = "visit",
        subjid = "id",
        group = "group",
        covariates = "sex",
        strategy = "strategy",
        outcome = "outcome"
    )

    suppressWarnings({
        msg <- capture.output({
            x <- draws(
                dat,
                dat_ice,
                vars,
                method_bayes(n_samples = 2),
                quiet = FALSE
            )
        })
    })
    expect_true(length(msg) > 0)

    suppressWarnings({
        msg <- capture.output({
            x <- draws(
                dat,
                dat_ice,
                vars,
                method_bayes(n_samples = 2),
                quiet = TRUE
            )
        })
    })
    expect_true(length(msg) == 0)
})


test_that("as_indices", {
    result_actual <- as_indices(c("1100"))
    result_expected <- list(c(1, 2, 999, 999))
    expect_equal(result_actual, result_expected)

    result_actual <- as_indices(c(
        "10101",
        "11010",
        "00000",
        "11111",
        "01111",
        "11110",
        "10111",
        "10000",
        "01000",
        "00001"
    ))

    result_expected <- list(
        c(1, 3, 5, 999, 999),
        c(1, 2, 4, 999, 999),

        c(999, 999, 999, 999, 999),
        c(1, 2, 3, 4, 5),

        c(2, 3, 4, 5, 999),
        c(1, 2, 3, 4, 999),
        c(1, 3, 4, 5, 999),

        c(1, 999, 999, 999, 999),
        c(2, 999, 999, 999, 999),
        c(5, 999, 999, 999, 999)
    )
    expect_equal(result_actual, result_expected)

    expect_error(as_indices(c("12")), "must be 0 or 1")
    expect_error(as_indices(c("11", "1")), "same length")
    expect_error(as_indices(c("11", "111")), "same length")
})

test_that("prepare_stan_data creates valid continuous Stan data", {
    stan_data <- prepare_stan_data(
        ddat = matrix(c(1, 2, 3, 4), ncol = 1),
        subjid = factor(c("1", "1", "2", "2")),
        visit = factor(c("1", "2", "1", "2")),
        outcome = c(1, 2, 3, 4),
        group = factor(c("A", "A", "B", "B"))
    )

    expect_s3_class(stan_data, "stan_data_continuous")
})


test_that("get_pattern_groups", {
    dat <- tibble(
        V1 = c(1, 2, 3, 4, 5, 6),
        V2 = c(9, 8, 7, 6, 5, 6),
        subjid = c("1", "1", "1", "2", "2", "2"),
        visit = c(1, 2, 3, 1, 2, 3),
        group = c(1, 1, 1, 1, 1, 1),
        is_avail = c(1, 1, 0, 1, 0, 1)
    )
    results_actual <- get_pattern_groups(dat) |> as_tibble()
    results_expected <- tibble(
        subjid = c("1", "2"),
        group = c(1, 1),
        pattern = c("110", "101"),
        pgroup = c(1, 2)
    )
    expect_equal(results_actual, results_expected)

    dat <- tibble(
        subjid = c("1", "1", "2", "2", "3", "3"),
        visit = c(1, 2, 1, 2, 1, 2),
        group = c(1, 1, 2, 2, 3, 3),
        is_avail = c(1, 1, 1, 1, 1, 1)
    )
    results_actual <- get_pattern_groups(dat) |> as_tibble()
    results_expected <- tibble(
        subjid = c("1", "2", "3"),
        group = c(1, 2, 3),
        pattern = c("11", "11", "11"),
        pgroup = c(1, 2, 3)
    )
    expect_equal(results_actual, results_expected)

    dat <- tibble(
        subjid = c("1", "1", "2", "2", "3", "3"),
        visit = c(1, 2, 1, 2, 1, 2),
        group = c(1, 1, 2, 2, 2, 2),
        is_avail = c(1, 1, 1, 1, 1, 1)
    )
    results_actual <- get_pattern_groups(dat) |> as_tibble()
    results_expected <- tibble(
        subjid = c("1", "2", "3"),
        group = c(1, 2, 2),
        pattern = c("11", "11", "11"),
        pgroup = c(1, 2, 2)
    )
    expect_equal(results_actual, results_expected)

    dat <- tibble(
        subjid = c("1", "2", "3", "1", "2", "3"),
        visit = c(1, 1, 1, 2, 2, 2),
        group = c(1, 2, 2, 1, 2, 2),
        is_avail = c(1, 1, 1, 1, 0, 1)
    )
    results_actual <- get_pattern_groups(dat) |> as_tibble()
    results_expected <- tibble(
        subjid = c("1", "2", "3"),
        group = c(1, 2, 2),
        pattern = c("11", "10", "11"),
        pgroup = c(1, 2, 3)
    )
    expect_equal(results_actual, results_expected)
})


test_that("get_pattern_groups_unique", {
    dat <- tibble(
        subjid = c("1", "2", "4", "5"),
        group = factor(c("a", "a", "a", "a")),
        pattern = c("11", "11", "11", "11"),
        pgroup = c(1, 1, 1, 1)
    )
    results_actual <- get_pattern_groups_unique(dat) |> as_tibble()
    results_expected <- tibble(
        pgroup = c(1),
        pattern = c("11"),
        group_n = c(1),
        n = c(4),
        n_avail = c(2)
    )
    expect_equal(results_actual, results_expected)

    dat <- tibble(
        subjid = c("1", "2", "4", "5"),
        group = factor(c("a", "a", "a", "b")),
        pattern = c("11", "11", "11", "10"),
        pgroup = c(1, 1, 1, 2)
    )
    results_actual <- get_pattern_groups_unique(dat) |> as_tibble()
    results_expected <- tibble(
        pgroup = c(1, 2),
        pattern = c("11", "10"),
        group_n = c(1, 2),
        n = c(3, 1),
        n_avail = c(2, 1)
    )
    expect_equal(results_actual, results_expected)

    dat <- tibble(
        subjid = c("1", "2", "4", "5"),
        group = factor(c("a", "a", "b", "b")),
        pattern = c("11", "11", "11", "10"),
        pgroup = c(1, 1, 2, 3)
    )
    results_actual <- get_pattern_groups_unique(dat) |> as_tibble()
    results_expected <- tibble(
        pgroup = c(1, 2, 3),
        pattern = c("11", "11", "10"),
        group_n = c(1, 2, 2),
        n = c(2, 1, 1),
        n_avail = c(2, 2, 1)
    )
    expect_equal(results_actual, results_expected)

    dat <- tibble(
        subjid = c("1", "2", "4", "5"),
        group = factor(c("b", "a", "a", "b")),
        pattern = c("00", "11", "11", "10"),
        pgroup = c(3, 1, 1, 2)
    )
    results_actual <- get_pattern_groups_unique(dat) |> as_tibble()
    results_expected <- tibble(
        pgroup = c(1, 2, 3),
        pattern = c("11", "10", "00"),
        group_n = c(1, 2, 2),
        n = c(2, 1, 1),
        n_avail = c(2, 1, 0)
    )
    expect_equal(results_actual, results_expected)
})

test_prepare_prior_params <- function(cov_struct, expected_params_dim) {
    mcoefs <- list(
        "int" = 10,
        "age" = 3,
        "sex" = 6,
        "trtslope" = 7
    )
    sigma <- as_vcov(c(3, 5, 7), c(0.1, 0.4, 0.7))

    dat <- get_mcmc_sim_dat(1000, mcoefs, sigma)
    mat <- model.matrix(
        data = dat,
        ~ 1 + sex + age + group + visit + group * visit
    )

    # Same cov across groups.
    mmrm_initial <- fit_mmrm(
        designmat = mat,
        outcome = dat$outcome,
        subjid = dat$id,
        visit = dat$visit,
        group = dat$group,
        cov_struct = cov_struct,
        REML = TRUE,
        same_cov = TRUE
    )

    result <- prepare_prior_params(
        stan_data = list(),
        covariance = cov_struct,
        prior_cov = "default",
        mmrm_initial = mmrm_initial,
        same_cov = TRUE
    )

    expected_params <- names(expected_params_dim)
    expect_true(
        is.list(result) && setequal(names(result), expected_params)
    )
    for (param in expected_params) {
        is_matrix_res <- is.matrix(result[[param]]) &&
            nrow(result[[param]]) == 1
        is_list_res <- is.list(result[[param]]) && length(result[[param]]) == 1
        is_array_res <- is.array(result[[param]]) &&
            length(result[[param]]) == 1
        if (is_matrix_res) {
            expect_equal(
                ncol(result[[param]]),
                unname(expected_params_dim[param])
            )
        } else if (is_list_res) {
            expect_true(
                length(result[[param]][[1]]) == expected_params_dim[param]
            )
        } else if (is_array_res) {
            expect_true(
                dim(result[[param]]) == expected_params_dim[param]
            )
        } else {
            stop("Unexpected result type for parameter: ", param)
        }
    }

    # Separate cov across groups.
    mmrm_initial <- fit_mmrm(
        designmat = mat,
        outcome = dat$outcome,
        subjid = dat$id,
        visit = dat$visit,
        group = dat$group,
        cov_struct = cov_struct,
        REML = TRUE,
        same_cov = FALSE
    )

    result <- prepare_prior_params(
        stan_data = list(),
        covariance = cov_struct,
        prior_cov = "default",
        mmrm_initial = mmrm_initial,
        same_cov = FALSE
    )
    expect_true(
        is.list(result) && setequal(names(result), expected_params)
    )
    for (param in expected_params) {
        is_matrix_res <- is.matrix(result[[param]]) &&
            nrow(result[[param]]) == 2
        is_list_res <- is.list(result[[param]]) && length(result[[param]]) == 2
        is_array_res <- is.array(result[[param]]) &&
            length(result[[param]]) == 2
        expect_true(is_list_res || is_array_res || is_matrix_res)
    }
}

test_that("prepare_prior_params gives one row of correlations per group with two visits", {
    set.seed(2152)
    mcoefs <- list("int" = 10, "age" = 3, "sex" = 6, "trtslope" = 7)
    dat <- get_mcmc_sim_dat(200, mcoefs, as_vcov(c(3, 5), 0.4))
    mat <- model.matrix(data = dat, ~ 1 + sex + age + group + visit)
    for (cov_struct in c("ad", "adh", "toep", "toeph")) {
        for (same_cov in c(TRUE, FALSE)) {
            mmrm_initial <- fit_mmrm(
                designmat = mat,
                outcome = dat$outcome,
                subjid = dat$id,
                visit = dat$visit,
                group = dat$group,
                cov_struct = cov_struct,
                same_cov = same_cov
            )
            result <- prepare_prior_params(
                stan_data = list(),
                covariance = cov_struct,
                prior_cov = "default",
                mmrm_initial = mmrm_initial,
                same_cov = same_cov
            )
            expect_equal(dim(result$rhos_par), c(ifelse(same_cov, 1, 2), 1))
        }
    }
})

test_that("continuous Stan data carries the LKJ shape for shared and separate matrices", {
    sigma <- list(diag(2), 2 * diag(2))
    for (same_cov in c(TRUE, FALSE)) {
        for (eta in list(NULL, 4)) {
            stan <- prepare_prior_params(
                list(),
                "us",
                "lkj",
                list(sigma = sigma),
                same_cov,
                eta
            )
            expect_identical(stan$lkj_eta, if (is.null(eta)) 1 else eta)
            expect_identical(stan$Sigma_par, if (same_cov) sigma[1L] else sigma)
        }
    }
    stan <- prepare_prior_params(
        list(),
        "us",
        "default",
        list(sigma = sigma),
        TRUE
    )
    expect_false("lkj_eta" %in% names(stan))
})

test_that("prepare_prior_params works for AR1", {
    skip_if_not(is_extended_test())

    set.seed(2151)
    test_prepare_prior_params("ar1", c("sd_par" = 1, "rho_par" = 1))
})

test_that("prepare_prior_params works for heterogeneous AR1", {
    skip_if_not(is_extended_test())

    set.seed(2153)
    test_prepare_prior_params("ar1h", c("sds_par" = 3, "rho_par" = 1))
})

test_that("prepare_prior_params works for compound symmetry", {
    skip_if_not(is_extended_test())

    set.seed(2151)
    test_prepare_prior_params("cs", c("sd_par" = 1, "rho_par" = 1))
})

test_that("prepare_prior_params works for heterogeneous compound symmetry", {
    skip_if_not(is_extended_test())

    set.seed(2153)
    test_prepare_prior_params("csh", c("sds_par" = 3, "rho_par" = 1))
})

test_that("prepare_prior_params works for antedependence", {
    skip_if_not(is_extended_test())

    set.seed(2151)
    test_prepare_prior_params("ad", c("sd_par" = 1, "rhos_par" = 2))
})

test_that("prepare_prior_params works for heterogeneous antedependence", {
    skip_if_not(is_extended_test())

    set.seed(2153)
    test_prepare_prior_params("adh", c("sds_par" = 3, "rhos_par" = 2))
})

test_that("prepare_prior_params works for Toeplitz", {
    skip_if_not(is_extended_test())

    set.seed(2111)
    test_prepare_prior_params("toep", c("sd_par" = 1, "rhos_par" = 2))
})

test_that("prepare_prior_params works for heterogeneous Toeplitz", {
    skip_if_not(is_extended_test())

    set.seed(2143)
    test_prepare_prior_params("toeph", c("sds_par" = 3, "rhos_par" = 2))
})

test_that("fit_mcmc can recover known values with same_cov = TRUE", {
    skip_if_not(is_extended_test())

    set.seed(2151)

    mcoefs <- list(
        "int" = 10,
        "age" = 3,
        "sex" = 6,
        "trtslope" = 7
    )
    sigma <- as_vcov(c(3, 5, 7), c(0.1, 0.4, 0.7))

    dat <- get_mcmc_sim_dat(1000, mcoefs, sigma)
    mat <- model.matrix(
        data = dat,
        ~ 1 + sex + age + group + visit + group * visit
    )

    method <- method_bayes(
        n_samples = 600,
        same_cov = TRUE,
        control = control_bayes(
            warmup = 200,
            thin = 3
        )
    )

    ### No missingness
    fit <- fit_mcmc(
        designmat = mat,
        outcome = dat$outcome,
        group = dat$group,
        subjid = dat$id,
        visit = dat$visit,
        method = method,
        quiet = TRUE
    )

    # Reuse the fitted model to check the public diagnostics together.
    diagnostics <- check_mcmc(fit$fit, method$n_samples)
    expect_equal(diagnostics$ESS, check_ESS(fit$fit, method$n_samples))
    expect_equal(diagnostics$rhat, check_rhat(fit$fit))
    expect_equal(diagnostics$bfmi, check_hmc_diagn(fit$fit))

    beta_within <- get_within(fit$samples$beta, c(10, 6, 3, 7, 0, 0, 7, 14))
    assert_that(all(beta_within$inside))

    sigma_within <- get_within(
        get_shared_sigma_draws(fit$samples$sigma),
        unlist(as.list(sigma))
    )
    assert_that(all(sigma_within$inside))

    # check extract_draws() worked properly
    test_extract_draws(
        extract_draws(fit$fit, method$n_samples),
        same_cov = TRUE,
        n_groups = 2,
        n_visits = 3
    )

    ### Random missingness patterns
    set.seed(3190)
    dat2 <- dat |>
        mutate(outcome = if_else(rbinom(n(), 1, 0.3) == 1, NA_real_, outcome))

    fit <- fit_mcmc(
        designmat = mat,
        outcome = dat2$outcome,
        group = dat2$group,
        subjid = dat2$id,
        visit = dat2$visit,
        method = method,
        quiet = TRUE
    )

    beta_within <- get_within(fit$samples$beta, c(10, 6, 3, 7, 0, 0, 7, 14))
    assert_that(all(beta_within$inside))

    sigma_within <- get_within(
        get_shared_sigma_draws(fit$samples$sigma),
        unlist(as.list(sigma))
    )
    assert_that(all(sigma_within$inside))

    # check extract_draws() worked properly
    test_extract_draws(
        extract_draws(fit$fit, method$n_samples),
        same_cov = TRUE,
        n_groups = 2,
        n_visits = 3
    )

    ### Missingness affecting specific groups
    set.seed(3190)
    dat2 <- dat |>
        mutate(
            outcome = if_else(
                rbinom(n(), 1, 0.5) == 1 &
                    visit != "visit_1" &
                    group == "B" &
                    age > 0.3,
                NA_real_,
                outcome
            )
        )

    fit <- fit_mcmc(
        designmat = mat,
        outcome = dat2$outcome,
        group = dat2$group,
        subjid = dat2$id,
        visit = dat2$visit,
        method = method,
        quiet = TRUE
    )

    beta_within <- get_within(fit$samples$beta, c(10, 6, 3, 7, 0, 0, 7, 14))
    assert_that(all(beta_within$inside))

    sigma_within <- get_within(
        get_shared_sigma_draws(fit$samples$sigma),
        unlist(as.list(sigma))
    )
    assert_that(all(sigma_within$inside))

    # check extract_draws() worked properly
    test_extract_draws(
        extract_draws(fit$fit, method$n_samples),
        same_cov = TRUE,
        n_groups = 2,
        n_visits = 3
    )
})

test_that("fit_mcmc returns error if mmrm on original sample fails", {
    set.seed(101)
    skip_if_not(is_core_test())
    mcoefs <- list(
        "int" = 10,
        "age" = 3,
        "sex" = 6,
        "trtslope" = 7
    )
    sigma <- as_vcov(c(3, 5, 7), c(0.1, 0.4, 0.7))

    dat <- get_mcmc_sim_dat(100, mcoefs, sigma)
    mat <- model.matrix(
        data = dat,
        ~ 1 + sex + age + group + visit + group * visit
    )
    # Keep the design full rank so validation reaches the MMRM failure path.
    local_mocked_bindings(
        fit_mmrm = function(...) list(failed = TRUE),
        .package = "rbmi"
    )

    method <- method_bayes(
        n_samples = 2,
        control = control_bayes(thin = 10)
    )

    expect_error(
        fit_mcmc(
            designmat = mat,
            outcome = dat$outcome,
            group = dat$group,
            subjid = dat$id,
            visit = dat$visit,
            method = method,
            quiet = TRUE
        ),
        "Fitting MMRM to original dataset failed"
    )

    method <- method_bayes(
        n_samples = 2,
        same_cov = FALSE,
        control = control_bayes(thin = 10)
    )

    expect_error(
        fit_mcmc(
            designmat = mat,
            outcome = dat$outcome,
            group = dat$group,
            subjid = dat$id,
            visit = dat$visit,
            method = method,
            quiet = TRUE
        ),
        "Fitting MMRM to original dataset failed"
    )
})

test_that("fit_mcmc reports an informative error if Stan cannot sample", {
    set.seed(101)
    skip_if_not(is_core_test())
    mcoefs <- list(
        "int" = 10,
        "age" = 3,
        "sex" = 6,
        "trtslope" = 7
    )
    sigma <- as_vcov(c(3, 5, 7), c(0.1, 0.4, 0.7))

    dat <- get_mcmc_sim_dat(100, mcoefs, sigma)
    mat <- model.matrix(
        data = dat,
        ~ 1 + sex + age + group + visit + group * visit
    )

    # `theta` has one element per design column, so this initial value is rejected.
    method <- method_bayes(
        n_samples = 2,
        control = control_bayes(
            warmup = 10,
            thin = 1,
            init = function() list(theta = 1)
        )
    )

    expect_error(
        capture.output(
            fit_mcmc(
                designmat = mat,
                outcome = dat$outcome,
                group = dat$group,
                subjid = dat$id,
                visit = dat$visit,
                method = method,
                quiet = TRUE
            )
        ),
        "Stan sampling failed (error occurred during calling the sampler; sampling not done)",
        fixed = TRUE
    )
})


test_that("fit_mcmc can recover known values with same_cov = FALSE", {
    skip_if_not(is_extended_test())

    set.seed(151)

    mcoefs <- list(
        "int" = 10,
        "age" = 3,
        "sex" = 6,
        "trtslope" = 7
    )
    sigma_a <- as_vcov(c(3, 5, 7), c(0.1, 0.4, 0.7))
    sigma_b <- as_vcov(c(6, 9, 3), c(0.8, 0.2, 0.5))

    dat <- bind_rows(
        get_mcmc_sim_dat(1200, mcoefs, sigma_a) |>
            dplyr::filter(group == "A") |>
            mutate(id = paste0(id, "A")),

        get_mcmc_sim_dat(1200, mcoefs, sigma_b) |>
            dplyr::filter(group == "B") |>
            mutate(id = paste0(id, "B"))
    )

    mat <- model.matrix(
        data = dat,
        ~ 1 + sex + age + group + visit + group * visit
    )

    method <- method_bayes(
        n_samples = 250,
        same_cov = FALSE,
        control = control_bayes(
            warmup = 100,
            thin = 3
        )
    )

    ### No missingness
    fit <- fit_mcmc(
        designmat = mat,
        outcome = dat$outcome,
        group = dat$group,
        subjid = dat$id,
        visit = dat$visit,
        method = method,
        quiet = TRUE
    )

    beta_within <- get_within(fit$samples$beta, c(10, 6, 3, 7, 0, 0, 7, 14))
    assert_that(all(beta_within$inside))

    sig_a <- lapply(fit$samples$sigma, function(x) x[[1]])
    sigma_a_within <- get_within(sig_a, unlist(as.list(sigma_a)))
    assert_that(all(sigma_a_within$inside))

    sig_b <- lapply(fit$samples$sigma, function(x) x[[2]])
    sigma_b_within <- get_within(sig_b, unlist(as.list(sigma_b)))
    assert_that(all(sigma_b_within$inside))

    # check extract_draws() worked properly
    test_extract_draws(
        extract_draws(fit$fit, method$n_samples),
        same_cov = FALSE,
        n_groups = 2,
        n_visits = 3
    )

    ### Random missingness patterns
    set.seed(4812)
    dat2 <- dat |>
        mutate(outcome = if_else(rbinom(n(), 1, 0.2) == 1, NA_real_, outcome))

    fit <- fit_mcmc(
        designmat = mat,
        outcome = dat2$outcome,
        group = dat2$group,
        subjid = dat2$id,
        visit = dat2$visit,
        method = method,
        quiet = TRUE
    )

    beta_within <- get_within(fit$samples$beta, c(10, 6, 3, 7, 0, 0, 7, 14))
    assert_that(all(beta_within$inside))

    sig_a <- lapply(fit$samples$sigma, function(x) x[[1]])
    sigma_a_within <- get_within(sig_a, unlist(as.list(sigma_a)))
    assert_that(all(sigma_a_within$inside))

    sig_b <- lapply(fit$samples$sigma, function(x) x[[2]])
    sigma_b_within <- get_within(sig_b, unlist(as.list(sigma_b)))
    assert_that(all(sigma_b_within$inside))

    # check extract_draws() worked properly
    test_extract_draws(
        extract_draws(fit$fit, method$n_samples),
        same_cov = FALSE,
        n_groups = 2,
        n_visits = 3
    )
})

test_that("burn_in and burn_between arguments to method_bayes are deprecated", {
    expect_error(
        {
            method <- method_bayes(
                n_samples = 250,
                burn_in = 100,
                same_cov = FALSE
            )
        },
        regexp = "burn_in.*deprecated"
    )

    expect_error(
        {
            method <- method_bayes(
                n_samples = 250,
                burn_between = 10,
                same_cov = FALSE
            )
        },
        regexp = "burn_between.*deprecated"
    )
})

test_that("fit_mcmc works with multiple chains", {
    skip_if_not(is_extended_test())

    set.seed(3459)

    mcoefs <- list(
        "int" = 10,
        "age" = 3,
        "sex" = 6,
        "trtslope" = 7
    )
    sigma <- as_vcov(c(3, 5, 7), c(0.1, 0.4, 0.7))

    dat <- get_mcmc_sim_dat(1000, mcoefs, sigma)
    mat <- model.matrix(
        data = dat,
        ~ 1 + sex + age + group + visit + group * visit
    )

    method <- method_bayes(
        n_samples = 200,
        same_cov = TRUE,
        control = control_bayes(
            warmup = 200,
            thin = 3,
            chains = 3
        )
    )

    fit <- fit_mcmc(
        designmat = mat,
        outcome = dat$outcome,
        group = dat$group,
        subjid = dat$id,
        visit = dat$visit,
        method = method,
        quiet = TRUE
    )
    expect_true(length(fit$samples$beta) == method$n_samples)
    expect_true(length(fit$samples$sigma) == method$n_samples)

    beta_within <- get_within(fit$samples$beta, c(10, 6, 3, 7, 0, 0, 7, 14))
    assert_that(all(beta_within$inside))

    sigma_within <- get_within(
        get_shared_sigma_draws(fit$samples$sigma),
        unlist(as.list(sigma))
    )
    assert_that(all(sigma_within$inside))

    # check extract_draws() worked properly
    test_extract_draws(
        extract_draws(fit$fit, method$n_samples),
        same_cov = TRUE,
        n_groups = 2,
        n_visits = 3
    )
})

test_fit_mcmc <- function(
    cov_struct,
    sigma,
    prior_cov = "default",
    init = "random",
    same_cov = FALSE
) {
    mcoefs <- list(
        "int" = 10,
        "age" = 3,
        "sex" = 6,
        "trtslope" = 7
    )

    dat <- get_mcmc_sim_dat(1000, mcoefs, sigma)
    mat <- model.matrix(
        data = dat,
        ~ 1 + sex + age + group + visit + group * visit
    )

    if (init == "mmrm") {
        expect_warning(
            control <- control_bayes(
                warmup = 200,
                thin = 3,
                chains = 3,
                init = init
            ),
            "starts all 3 chains at the same values"
        )
    } else {
        control <- control_bayes(
            warmup = 200,
            thin = 3,
            chains = 3,
            init = init
        )
    }
    method <- method_bayes(
        covariance = cov_struct,
        n_samples = 500,
        same_cov = same_cov,
        prior_cov = prior_cov,
        control = control
    )

    fit <- fit_mcmc(
        designmat = mat,
        outcome = dat$outcome,
        group = dat$group,
        subjid = dat$id,
        visit = dat$visit,
        method = method,
        quiet = TRUE
    )
    expect_true(length(fit$samples$beta) == method$n_samples)
    expect_true(length(fit$samples$sigma) == method$n_samples)

    beta_within <- get_within(fit$samples$beta, c(10, 6, 3, 7, 0, 0, 7, 14))
    assert_that(all(beta_within$inside))

    sigma_within <- get_within(
        if (same_cov) {
            get_shared_sigma_draws(fit$samples$sigma)
        } else {
            fit$samples$sigma
        },
        rep(unlist(as.list(sigma)), ifelse(same_cov, 1, 2))
    )
    assert_that(all(sigma_within$inside))

    # check extract_draws() worked properly
    test_extract_draws(
        extract_draws(fit$fit, method$n_samples),
        same_cov = same_cov,
        n_groups = 2,
        n_visits = 3
    )
}

test_that("fit_mcmc works with AR1 covariance model", {
    skip_if_not(is_extended_test())

    rho <- 0.3
    ar1_corr <- ar1_matrix(rho, 3)
    sd <- 2
    sigma <- sd^2 * ar1_corr

    set.seed(3459)
    test_fit_mcmc("ar1", sigma = sigma)

    set.seed(2412)
    test_fit_mcmc("ar1", sigma = sigma, init = "mmrm")

    set.seed(7399)
    test_fit_mcmc("ar1", sigma = sigma, init = "mmrm", same_cov = FALSE)
})

test_that("fit_mcmc works with unstructured covariance model with LKJ prior", {
    skip_if_not(is_extended_test())

    sigma <- as_vcov(c(3, 5, 7), c(0.1, 0.4, 0.7))

    set.seed(3459)
    test_fit_mcmc("us", sigma = sigma, prior_cov = "lkj")

    set.seed(3459)
    test_fit_mcmc("us", sigma = sigma, prior_cov = "lkj", init = "mmrm")

    set.seed(3459)
    test_fit_mcmc("us", sigma = sigma, prior_cov = "lkj", same_cov = FALSE)
})

test_that("fit_mcmc works with heterogeneous AR1 covariance model", {
    skip_if_not(is_extended_test())

    rho <- 0.5
    ar1_corr <- ar1_matrix(rho, 3)
    sds <- c(1, 2, 3)
    sigma <- diag(sds) %*% ar1_corr %*% diag(sds)

    set.seed(3459)
    test_fit_mcmc("ar1h", sigma = sigma)

    set.seed(3459)
    test_fit_mcmc("ar1h", sigma = sigma, init = "mmrm")

    set.seed(3459)
    test_fit_mcmc("ar1h", sigma = sigma, same_cov = FALSE)
})

test_that("fit_mcmc works with compound symmetry covariance model", {
    skip_if_not(is_extended_test())

    rho <- 0.5
    cs_corr <- cs_matrix(rho, 3)
    sd <- 2
    sigma <- sd^2 * cs_corr

    set.seed(3459)
    test_fit_mcmc("cs", sigma = sigma)

    set.seed(3459)
    test_fit_mcmc("cs", sigma = sigma, init = "mmrm")

    set.seed(3459)
    test_fit_mcmc("cs", sigma = sigma, same_cov = FALSE)

    # The smallest eigenvalue of cs_matrix(rho, n) is 1 + (n - 1) * rho.
    n_visits <- 3
    rho_min <- -1 / (n_visits - 1)
    expect_equal(min(eigen(cs_matrix(rho_min, n_visits))$values), 0)

    # At rho_min itself the covariance matrix is singular.
    set.seed(3459)
    test_fit_mcmc("cs", sigma = sd^2 * cs_matrix(rho_min + 0.1, n_visits))
})

test_that("fit_mcmc works with heterogeneous compound symmetry covariance model", {
    skip_if_not(is_extended_test())

    rho <- 0.5
    cs_corr <- cs_matrix(rho, 3)
    sds <- c(1, 2, 3)
    sigma <- diag(sds) %*% cs_corr %*% diag(sds)

    set.seed(3459)
    test_fit_mcmc("csh", sigma = sigma)

    set.seed(3459)
    test_fit_mcmc("csh", sigma = sigma, init = "mmrm")

    set.seed(3459)
    test_fit_mcmc("csh", sigma = sigma, same_cov = FALSE, init = "mmrm")

    n_visits <- 3
    rho_min <- -1 / (n_visits - 1)
    set.seed(3459)
    test_fit_mcmc(
        "csh",
        sigma = diag(sds) %*% cs_matrix(rho_min + 0.1, n_visits) %*% diag(sds)
    )
})

test_that("fit_mcmc works with antedependence covariance model", {
    skip_if_not(is_extended_test())

    rhos <- c(0.5, 0.4)
    ad_corr <- ad_matrix(rhos)
    sd <- 2
    sigma <- sd^2 * ad_corr

    set.seed(3459)
    test_fit_mcmc("ad", sigma = sigma)

    set.seed(2355)
    test_fit_mcmc("ad", sigma = sigma, init = "mmrm")

    set.seed(3459)
    test_fit_mcmc("ad", sigma = sigma, same_cov = FALSE)
})

test_that("fit_mcmc works with heterogeneous antedependence covariance model", {
    skip_if_not(is_extended_test())

    rhos <- c(0.5, 0.4)
    ad_corr <- ad_matrix(rhos)
    sds <- c(1, 2, 3)
    sigma <- diag(sds) %*% ad_corr %*% diag(sds)

    set.seed(3459)
    test_fit_mcmc("adh", sigma = sigma)

    set.seed(2355)
    test_fit_mcmc("adh", sigma = sigma, init = "mmrm")

    set.seed(3459)
    test_fit_mcmc("adh", sigma = sigma, same_cov = FALSE)
})

test_that("fit_mcmc works with Toeplitz covariance model", {
    skip_if_not(is_extended_test())

    rhos <- c(0.5, 0.4)
    toep_corr <- toep_matrix(rhos)
    sd <- 2
    sigma <- sd^2 * toep_corr

    set.seed(3459)
    test_fit_mcmc("toep", sigma = sigma)

    set.seed(2355)
    test_fit_mcmc("toep", sigma = sigma, init = "mmrm")

    set.seed(3459)
    test_fit_mcmc("toep", sigma = sigma, same_cov = FALSE)
})

test_that("fit_mcmc works with heterogeneous Toeplitz covariance model", {
    skip_if_not(is_extended_test())

    rhos <- c(0.5, 0.4)
    toep_corr <- toep_matrix(rhos)
    sds <- c(1, 2, 3)
    sigma <- diag(sds) %*% toep_corr %*% diag(sds)

    set.seed(1459)
    test_fit_mcmc("toeph", sigma = sigma)

    set.seed(4355)
    test_fit_mcmc("toeph", sigma = sigma, init = "mmrm")

    set.seed(6459)
    test_fit_mcmc("toeph", sigma = sigma, same_cov = FALSE)
})

expect_mmrm_init <- function(
    covariance,
    prior_cov = "default",
    same_cov = FALSE,
    group_levels = c("A", "B")
) {
    set.seed(5112)
    mcoefs <- list("int" = 10, "age" = 3, "sex" = 6, "trtslope" = 7)
    dat <- get_mcmc_sim_dat(200, mcoefs, as_vcov(c(3, 5, 7), c(0.1, 0.4, 0.7)))
    dat$group <- factor(dat$group, levels = group_levels)
    mat <- model.matrix(
        data = dat,
        ~ 1 + sex + age + group + visit + group * visit
    )

    method <- method_bayes(
        covariance = covariance,
        prior_cov = prior_cov,
        same_cov = same_cov,
        n_samples = 20,
        control = control_bayes(warmup = 20, thin = 1, init = "mmrm")
    )
    fit <- suppressWarnings(fit_mcmc(
        designmat = mat,
        outcome = dat$outcome,
        group = dat$group,
        subjid = dat$id,
        visit = dat$visit,
        method = method,
        quiet = TRUE
    ))
    # Fit the reference MMRM on the same scale as Stan's stored initial values.
    model_df <- cbind(dat$outcome, mat)
    scaled <- scalerConstructor$new(model_df)$scale(model_df)
    mmrm <- fit_mmrm(
        designmat = scaled[, -1, drop = FALSE],
        outcome = scaled[, 1],
        subjid = dat$id,
        visit = dat$visit,
        group = dat$group,
        cov_struct = covariance,
        REML = TRUE,
        same_cov = same_cov
    )

    inits <- rstan::get_inits(fit$fit)[[1]]
    expect_equal(as.vector(inits$beta), mmrm$beta, tolerance = 1e-6)
    for (g in seq_len(ifelse(same_cov, 1, 2))) {
        expect_equal(
            inits$Sigma[g, , ],
            mmrm$sigma[[g]],
            tolerance = 1e-6,
            ignore_attr = TRUE
        )
    }
}

test_that("fit_mcmc starts the chain at the MMRM estimates with init = 'mmrm'", {
    skip_if_not(is_core_test())
    expect_mmrm_init("us")
    expect_mmrm_init("us", same_cov = TRUE)
})

test_that("fit_mcmc starts all covariance models at the MMRM estimates", {
    skip_if_not(is_extended_test())
    expect_mmrm_init("us", prior_cov = "lkj")
    expect_mmrm_init("us", prior_cov = "lkj", same_cov = TRUE)
    structures <- c("ar1", "ar1h", "cs", "csh", "ad", "adh", "toep", "toeph")
    for (covariance in structures) {
        expect_mmrm_init(covariance)
        # Stan indexes groups by factor level, not alphabetically.
        expect_mmrm_init(covariance, group_levels = c("B", "A"))
    }
    expect_mmrm_init("ar1h", same_cov = TRUE)
})


test_that("unidentified design terms handles rank and empty matrices", {
    design <- cbind(intercept = 1, x = 1:4)
    expect_identical(unidentified_design_terms(design), character(0))
    expect_identical(
        unidentified_design_terms(cbind(design, duplicate = 2 * design[, 2])),
        "duplicate"
    )
    expect_identical(
        unidentified_design_terms(design[FALSE, ]),
        colnames(design)
    )
    expect_identical(
        unidentified_design_terms(matrix(0, 4, 2)),
        c("column 1", "column 2")
    )
    expect_identical(
        unidentified_design_terms(matrix(numeric(), 4, 0)),
        character(0)
    )
})


test_that("unidentified design terms supports data frames and name overrides", {
    design <- data.frame(intercept = rep(1, 4), absent = rep(0, 4))
    expect_identical(unidentified_design_terms(design), "absent")
    expect_identical(unidentified_design_terms(design, c("a", "b")), "b")
    expect_identical(
        unidentified_design_terms(unname(as.matrix(design))),
        "column 2"
    )
})


test_that("continuous rank checks use all observed outcomes", {
    design <- cbind(intercept = 1, groupB = c(0, 0, 1, 1))
    expect_null(check_continuous_design_rank(design, c(-1, 0, -2, 0)))
    expect_null(check_continuous_design_rank(
        as.data.frame(design),
        c(NA, 0, -2, NA)
    ))
    expect_error(
        check_continuous_design_rank(design, c(-1, 0, NA, NA)),
        "observed-outcome design matrix is rank deficient.*`groupB`"
    )
    expect_error(
        check_continuous_design_rank(design, rep(NA_real_, 4)),
        "`intercept`, `groupB`"
    )
})


test_that("continuous rank checks name linearly dependent columns", {
    design <- cbind(intercept = 1, x = 1:4, duplicate = 2 * (1:4))
    expect_error(
        check_continuous_design_rank(design, 1:4),
        "`duplicate`"
    )
})


test_that("continuous rank checks use supplied, matrix, or fallback names", {
    design <- cbind(intercept = 1, groupB = c(0, 0, 1, 1))
    outcome <- c(-1, 0, NA, NA)
    expect_error(
        check_continuous_design_rank(design, outcome, c("(Intercept)", "armB")),
        "`armB`"
    )
    expect_error(check_continuous_design_rank(design, outcome), "`groupB`")
    expect_error(
        check_continuous_design_rank(unname(design), outcome),
        "`column 2`"
    )
})


test_that("continuous MCMC names terms without observed-outcome support", {
    design <- cbind(intercept = 1, groupB = c(0, 0, 1, 1))
    fit <- function(y, x = design, terms = colnames(x)) {
        fit_mcmc(
            outcome_type = "continuous",
            designmat = x,
            outcome = y,
            group = factor(c("A", "A", "B", "B")),
            subjid = factor(c("a", "a", "b", "b")),
            visit = factor(rep(1:2, 2)),
            duration = NULL,
            method = list(covariance = "us", same_cov = TRUE),
            scaler = list(),
            term_names = terms
        )
    }

    expect_error(
        fit(c(-1, 0, NA, NA)),
        "observed-outcome design matrix is rank deficient.*`groupB`"
    )
    # Reaching the initial MMRM verifies that zero and negative observations
    # contribute to the rank check, without running Stan sampling.
    local_mocked_bindings(
        fit_mmrm = function(...) stop("Reached initial MMRM"),
        .package = "rbmi"
    )
    expect_error(fit(c(-1, 0, -2, 0)), "Reached initial MMRM")
})


test_that("count Stan data names the model terms without positive-count support", {
    # Arm B has events only in period 1, so its period-2 interaction is not
    # identified by any positive count.
    subjid <- factor(rep(c("a", "b", "c", "d"), each = 2))
    group <- factor(rep(c("A", "A", "B", "B"), each = 2))
    period2 <- rep(c(0, 1), 4)
    design <- cbind(
        intercept = 1,
        groupB = as.integer(group == "B"),
        period2 = period2,
        groupB_period2 = as.integer(group == "B") * period2
    )
    expect_error(
        prepare_stan_data_count(
            ddat = design,
            subjid = subjid,
            duration = rep(1, 8),
            outcome = c(1, 2, 3, 1, 2, 0, 1, 0),
            group = group,
            same_cov = TRUE,
            term_names = c("(Intercept)", "groupB", "period2", "groupB:period2")
        ),
        "not identified by cells with positive counts.*`groupB:period2`"
    )
})
