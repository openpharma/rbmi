test_that("binary imputation preserves observations and uses the regular extraction contract", {
    skip_if_not_installed("TruncatedNormal")
    dat <- binary_trial()
    dat$outcome[2] <- NA_integer_
    ice <- data.frame(subjid = "b", visit = "late", strategy = "CIR")
    draws <- fixed_binary_draws(dat, ice)
    refs <- c(active = "control", control = "control")
    set.seed(29)
    imp <- impute(draws, references = refs)
    set.seed(29)
    expect_identical(
        imp$imputations,
        impute(draws, references = refs)$imputations
    )
    expect_s3_class(imp, "imputation_binary")
    completed <- extract_imputed_dfs(imp, c(3, 1), idmap = TRUE)
    expect_length(completed, 2)
    original <- draws$data$data$outcome
    for (data in completed) {
        expect_true(all(data$outcome %in% 0:1))
        expect_identical(
            data$outcome[!is.na(original)],
            original[!is.na(original)]
        )
        expect_identical(unname(attr(data, "idmap")), draws$data$ids)
    }
    expect_error(
        impute(draws, refs, data.frame(subjid = "b", strategy = "MAR")),
        "Refit"
    )
    ice$strategy <- "MAR"
    expect_error(
        impute(
            fixed_binary_draws(dat, ice),
            refs,
            data.frame(subjid = "b", strategy = "CIR")
        ),
        "Refit"
    )
})

test_that("latent sign conditioning gives the analytic binary response probabilities", {
    skip_if_not_installed("TruncatedNormal")
    rho <- sin(pi / 4)
    pars <- list(mu = c(0, 0), sigma = matrix(c(1, rho, rho, 1), 2))
    set.seed(481)
    rates <- vapply(
        0:1,
        function(y) {
            mean(replicate(1000, sample_binary_outcomes(c(y, NA), pars)))
        },
        numeric(1)
    )
    expect_true(all(abs(rates - c(.25, .75)) < .07))
})

test_that("binary strategy distributions use the fitted factor coding and covariance rules", {
    dat <- binary_trial()
    dat$outcome[dat$subjid == "a" & dat$visit == "late"] <- NA_integer_
    dat$group <- factor(dat$group, levels = c("control", "active"))
    ice <- data.frame(subjid = "a", visit = "late", strategy = "JR")
    sigma <- list(
        control = matrix(c(1, .6, .6, 1), 2),
        active = matrix(c(1, .2, .2, 1), 2)
    )
    vars <- set_vars(covariates = "status*group")
    prepared <- prepare_binary_trial(dat, ice, vars)
    beta <- seq_len(ncol(prepared$design)) / 10
    draws <- fixed_binary_draws(dat, ice, vars, beta = beta, sigma = sigma)
    refs <- c(active = "control", control = "control")
    subject <- draws$data$extract_by_id("a")
    actual <- as.numeric(
        binary_design_matrix(subject$data, draws$binary_design) %*% beta
    )
    reference_data <- subject$data
    reference_data$group[] <- "control"
    reference <- as.numeric(
        binary_design_matrix(reference_data, draws$binary_design) %*% beta
    )
    expect_equal(subject$data$status, c(0, 1))
    expect_false(isTRUE(all.equal(actual, reference)))

    captured <- NULL
    testthat::local_mocked_bindings(sample_binary_outcomes = function(y, pars) {
        captured <<- pars
        0L
    })
    skip_if_not_installed("TruncatedNormal")
    impute(draws, refs)
    expect_equal(unname(captured$mu), c(actual[1], reference[2]))
    expect_equal(
        captured$sigma,
        compute_sigma(sigma$active, sigma$control, c(TRUE, FALSE))
    )
    impute(draws, refs, data.frame(subjid = "a", strategy = "CIR"))
    expect_equal(
        unname(captured$mu),
        c(actual[1], actual[1] + reference[2] - reference[1])
    )
    expect_equal(
        captured$sigma,
        compute_sigma(sigma$active, sigma$control, c(TRUE, FALSE))
    )
    impute(draws, refs, data.frame(subjid = "a", strategy = "CR"))
    expect_equal(unname(captured$mu), reference)
    expect_equal(captured$sigma, sigma$control)
    impute(draws, refs, data.frame(subjid = "a", strategy = "LMCF"))
    expect_equal(unname(captured$mu), rep(actual[1], 2))
    expect_equal(captured$sigma, sigma$active)
    impute(
        fixed_binary_draws(dat, vars = vars, beta = beta, sigma = sigma),
        refs,
        data.frame(subjid = "a", strategy = "CR")
    )
    expect_equal(unname(captured$mu), actual)
    expect_equal(captured$sigma, sigma$active)
    ice$visit <- "early"
    ice$strategy <- "LMCF"
    expect_error(
        impute(fixed_binary_draws(dat, ice), refs),
        "scheduled pre-ICE visit"
    )
})

test_that("custom binary strategies receive the all-MAR visit mask", {
    skip_if_not_installed("TruncatedNormal")
    dat <- binary_trial()
    dat$outcome[1] <- NA_integer_
    masks <- list()
    custom <- function(pars_group, pars_ref, index_mar) {
        masks[[length(masks) + 1L]] <<- index_mar
        pars_ref
    }
    impute(
        fixed_binary_draws(dat, n = 1L),
        references = c(active = "control", control = "control"),
        update_strategy = data.frame(subjid = "a", strategy = "custom"),
        strategies = getStrategies(custom = custom)
    )
    expect_equal(masks, list(c(TRUE, TRUE)))
})
