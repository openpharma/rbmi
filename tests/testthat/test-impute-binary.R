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

binary_pattern_probabilities <- function(y, mu, sigma) {
    missing <- which(is.na(y))
    patterns <- as.matrix(expand.grid(rep(list(0:1), length(missing))))
    joint <- apply(patterns, 1, function(pattern) {
        v <- y
        v[missing] <- pattern
        mvtnorm::pmvnorm(
            lower = ifelse(v == 1, 0, -Inf),
            upper = ifelse(v == 1, Inf, 0),
            mean = mu,
            sigma = sigma,
            algorithm = mvtnorm::Miwa()
        )[[1]]
    })
    stats::setNames(
        joint / sum(joint),
        apply(patterns, 1, paste, collapse = "")
    )
}

test_that("binary sampling matches the exact conditional response probabilities", {
    skip_if_not_installed("TruncatedNormal")
    skip_if_not_installed("mvtnorm")
    ar <- function(rho, n) rho^abs(outer(seq_len(n), seq_len(n), "-"))
    scale <- diag(sqrt(c(1, 1.5, 0.8)))
    cases <- list(
        list(y = c(1, NA, 0), mu = c(0.4, -0.3, 0.2), sigma = ar(0.7, 3)),
        list(
            y = c(1, NA, NA),
            mu = c(0.4, -0.3, 0.2),
            sigma = scale %*% ar(0.7, 3) %*% scale
        ),
        list(y = c(NA, NA), mu = c(0.5, -0.2), sigma = ar(0.6, 2)),
        # Discordant signs of highly correlated visits are rare a priori.
        list(
            y = c(1, 0, NA),
            mu = c(0.3, 0, 0.2),
            sigma = matrix(c(1, .98, .5, .98, 1, .4, .5, .4, 1), 3)
        )
    )
    n <- 4000
    set.seed(612)
    # max_tries = 0 sends every draw through the TruncatedNormal fallback.
    for (max_tries in c(64L, 0L)) {
        for (case in cases) {
            expected <- binary_pattern_probabilities(
                case$y,
                case$mu,
                case$sigma
            )
            draws <- replicate(n, {
                values <- sample_binary_outcomes(
                    case$y,
                    case[c("mu", "sigma")],
                    max_tries = max_tries
                )
                paste(values, collapse = "")
            })
            observed <- c(table(factor(draws, levels = names(expected)))) / n
            expect_true(all(
                abs(observed - expected) <
                    4 * sqrt(expected * (1 - expected) / n)
            ))
        }
    }
})

test_that("binary sampling conditions on observed signs that are unlikely a priori", {
    skip_if_not_installed("TruncatedNormal")
    sigma <- matrix(c(1, .9, .9, 1), 2)
    set.seed(87)
    expect_identical(
        replicate(
            200,
            sample_binary_outcomes(c(1, NA), list(mu = c(-6, 0), sigma = sigma))
        ),
        rep(1L, 200)
    )
    expect_identical(
        replicate(
            200,
            sample_binary_outcomes(c(0, NA), list(mu = c(6, 0), sigma = sigma))
        ),
        rep(0L, 200)
    )
})

test_that("binary sampling returns no values when every visit is observed", {
    skip_if_not_installed("TruncatedNormal")
    pars <- list(mu = c(0, 0), sigma = matrix(c(1, .5, .5, 1), 2))
    expect_identical(sample_binary_outcomes(c(1L, 0L), pars), integer())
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
