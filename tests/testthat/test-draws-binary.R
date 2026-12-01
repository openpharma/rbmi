test_that("binary preparation aligns scheduled predictors and preserves retrieved outcomes", {
    dat <- binary_trial()
    ice <- data.frame(subjid = "a", visit = "late", strategy = "CIR")
    prepared <- prepare_binary_trial(dat, ice, set_vars(covariates = "status"))
    row <- with(prepared$data$data, subjid == "a" & visit == "late")
    expect_equal(prepared$design[row, "status"], 1)
    expect_false(prepared$fit_mask[row])
    expect_false(prepared$data$is_missing$a[2])
    ice$strategy <- "MAR"
    expect_true(prepare_binary_trial(dat, ice, set_vars())$fit_mask[row])
    dat$outcome[1] <- 2
    expect_error(prepare_binary_trial(dat, NULL, set_vars()), "0, 1 or NA")
})

test_that("fit_mcmc passes the binary Stan input and resolved budget to a backend", {
    dat <- binary_trial()
    dat$outcome[c(2, 12)] <- NA
    X <- model.matrix(~ group * visit + status, dat)
    method <- method_bayes(
        same_cov = FALSE, prior_beta_sd = 2, n_samples = 7L,
        control = control_bayes(chains = 2L, warmup = 4L, thin = 3L)
    )
    expected <- prepare_stan_data_binary(X, dat$subjid, dat$visit, dat$outcome, dat$group, method)
    backend <- function(data, control, n_samples, groups) {
        expect_identical(data, expected)
        expect_equal(control$iter, 16L)
        expect_equal(n_samples, 7L)
        expect_identical(groups, levels(dat$group))
        "called"
    }
    expect_identical(fit_mcmc(
        "binary", X, dat$outcome, group = dat$group, subjid = dat$subjid,
        visit = dat$visit, method = method, binary_sampler = backend
    ), "called")
})

test_that("an additive binary model can use a flat prior with a missing cell", {
    dat <- binary_trial()
    dat$outcome[dat$visit == "late" & dat$group == "active"] <- NA_integer_
    prepared <- prepare_binary_trial(dat, NULL, set_vars())
    fitted <- extract_data_mnar_as_na(prepared$data)
    stan_data <- function(method, rows = seq_len(nrow(fitted))) {
        prepare_stan_data_binary(
            prepared$design[rows, , drop = FALSE],
            fitted$subjid[rows],
            fitted$visit[rows],
            fitted$outcome[rows],
            fitted$group[rows],
            method
        )
    }
    expect_equal(attr(prepared$terms, "term.labels"), c("group", "visit"))
    expect_equal(stan_data(method_bayes())$beta_sd, 0)
    saturated <- prepare_binary_trial(
        dat,
        NULL,
        set_vars(covariates = "group * visit")
    )
    expect_error(
        prepare_stan_data_binary(
            saturated$design,
            fitted$subjid,
            fitted$visit,
            fitted$outcome,
            fitted$group,
            method_bayes()
        ),
        "full-rank"
    )
    stan <- stan_data(method_bayes(prior_beta_sd = 2))
    expect_equal(
        stan_data(method_bayes(prior_beta_sd = 2), rev(seq_len(nrow(fitted)))),
        stan
    )
    expect_equal(stan$D, 2)
    expect_equal(stan$U, 4)
    expect_equal(stan$R, 12)
    expect_equal(sort(as.vector(stan$K)), c(1L, 2L))
    expect_equal(stan$beta_sd, 2)
    expect_error(
        draws(
            dat,
            vars = set_vars(),
            method = method_bayes(
                covariance = "ar1",
                prior_beta_sd = 2
            ),
            outcome = "binary"
        ),
        "covariance"
    )
    expect_error(
        draws(
            dat,
            vars = set_vars(),
            method = method_bayes(
                prior_beta_sd = 2,
                control = control_bayes(init = "mmrm")
            ),
            outcome = "binary"
        ),
        "requires continuous"
    )
    expect_error(
        draws(
            dat,
            vars = set_vars(),
            method = method_bayes(
                prior_beta_sd = 2,
                control = control_bayes(init = "unknown")
            ),
            outcome = "binary"
        ),
        "Binary init"
    )
})

test_that("flat binary priors reject complete and quasi-complete separation", {
    design <- cbind(1, c(-1, 0, 0, 1))
    expect_error(check_binary_flat_prior(design, c(0, 0, 0, 1)), "separation")
    expect_error(check_binary_flat_prior(design, c(0, 0, 1, 1)), "separation")
    expect_no_error(check_binary_flat_prior(design, c(0, 1, 1, 0)))
})

test_that("binary fits require an available outcome at every scheduled visit", {
    dat <- binary_trial()
    method <- method_bayes(prior_beta_sd = 2)
    ice <- data.frame(
        subjid = levels(dat$subjid),
        visit = "late",
        strategy = "CIR"
    )
    expect_error(
        draws(dat, ice, set_vars(), method, outcome = "binary"),
        "`late` visit"
    )
    dat$outcome[dat$visit == "late"] <- NA_integer_
    expect_error(
        draws(dat, vars = set_vars(), method = method, outcome = "binary"),
        "`late` visit"
    )
})

test_that("Stan returns paired binary coefficients and correlations", {
    skip_if_not(is_core_test())
    skip_if_not_installed("rstan")
    dat <- binary_trial()
    # binary_trial() repeats each response, which pushes the correlations to 1.
    dat$outcome[dat$visit == "late"] <- c(0L, 1L, 1L, 0L, 0L, 1L, 1L, 0L)
    fit <- expect_no_warning(draws(
        dat,
        vars = set_vars(),
        outcome = "binary",
        quiet = TRUE,
        method = method_bayes(
            same_cov = FALSE,
            n_samples = 200,
            # Allow longer trajectories at the fixed restart step size and
            # keep draws farther apart to reduce autocorrelation.
            control = control_bayes(
                warmup = 1000,
                chains = 2,
                thin = 5,
                seed = 731,
                two_step = TRUE,
                control = list(max_treedepth = 13)
            )
        )
    ))
    expect_s3_class(fit, "draws_binary")
    expect_length(fit$samples, 200)
    expect_length(fit$samples[[1]]$beta, 3)
    expect_named(fit$samples[[1]]$sigma, levels(dat$group))
    expect_equal(diag(fit$samples[[1]]$sigma$active), c(1, 1))
    expect_length(fit$diagnostics, 2)
    rho <- rstan::extract(fit$fit, pars = "rho")$rho
    for (g in seq_along(levels(dat$group))) {
        arm <- levels(dat$group)[g]
        expect_equal(
            vapply(fit$samples, function(s) s$sigma[[arm]][2, 1], numeric(1)),
            as.numeric(rho[seq_along(fit$samples), g, 1])
        )
    }
})

test_that("separate covariance groups receive their own arm's observations", {
    arms <- c("placebo", "low", "high")
    dat <- expand.grid(
        subjid = factor(seq_len(9)),
        visit = factor(c("early", "late"), levels = c("early", "late"))
    )
    dat$group <- factor(rep(arms, each = 3), levels = arms)[dat$subjid]
    dat$outcome <- rep(0:1, 9)
    dat$outcome[dat$subjid == "7" & dat$visit == "late"] <- NA_integer_
    prepared <- prepare_binary_trial(dat, NULL, set_vars())
    fitted <- extract_data_mnar_as_na(prepared$data)
    stan <- prepare_stan_data_binary(
        prepared$design,
        fitted$subjid,
        fitted$visit,
        fitted$outcome,
        fitted$group,
        method_bayes(same_cov = FALSE, prior_beta_sd = 2)
    )
    rows <- tapply(
        as.vector(stan$K * stan$n_subject),
        factor(as.vector(stan$cov_group), levels = 1:3),
        sum
    )
    expect_equal(stan$G, 3L)
    expect_equal(
        as.vector(rows),
        as.numeric(table(fitted$group[!is.na(fitted$outcome)]))
    )
})

test_that("separate binary covariances warn for every arm without paired responses", {
    subjid <- rep(1:4, each = 2)
    visit <- factor(rep(c("early", "late"), times = 4))
    group <- factor(
        rep(c("placebo", "low", "low", "high"), each = 2),
        levels = c("placebo", "low", "high")
    )
    # Low has data at both visits across subjects. High has no fitted responses.
    outcome <- c(0L, 1L, 0L, NA, NA, 1L, NA, NA)
    stan_data <- function(same_cov) {
        prepare_stan_data_binary(
            model.matrix(~ group + visit),
            subjid,
            visit,
            outcome,
            group,
            method_bayes(same_cov = same_cov, prior_beta_sd = 2)
        )
    }
    expect_warning(
        stan_data(FALSE),
        paste0(
            "No subject in group `low`, `high` has two or more fitted responses, ",
            "so its latent correlations come from the LKJ prior alone."
        ),
        fixed = TRUE
    )
    expect_no_warning(stan_data(TRUE))
})

test_that("binary predictor scaling preserves signs, column names and zero columns", {
    design <- cbind(intercept = 1, exposure = c(-4e12, 2e12), constant = 0)
    expected <- cbind(intercept = 1, exposure = c(-1, 0.5), constant = 0)
    expect_equal(scale_binary_design(design), expected)
})

test_that("a single scheduled visit fits group and covariates without a visit term", {
    dat <- droplevels(subset(binary_trial(), visit == "late"))
    data <- longDataConstructor$new(dat, set_vars(covariates = "status"))
    data$set_strategies(NULL)
    prepared <- prepare_mcmc_design(data, "binary")
    expect_equal(
        attr(prepared$binary_design$terms, "term.labels"),
        c("group", "status")
    )
    expect_equal(
        binary_design_matrix(data$data, prepared$binary_design),
        prepared$design
    )
})

test_that("small overlapping margins allow a flat prior and logistic ML", {
    dat <- expand.grid(i = 1:4, group = factor(c("a", "b")))
    dat$x <- c(-1, -1e-7, 1e-7, 1)[dat$i]
    dat$outcome <- c(0, 1, 0, 1)[dat$i]
    dat$visit <- factor("v")
    design <- model.matrix(~ group + x, dat)

    expect_true(check_binary_flat_prior(design, dat$outcome))
    contrast <- binary_logistic(dat, set_vars(covariates = "x"))
    expect_equal(contrast$log_odds_ratio_v$est, 0, tolerance = 1e-8)

    dat$outcome <- c(0, 0, 1, 1)[dat$i]
    expect_true(binary_design_separated(design, dat$outcome))
    design[, "x"] <- c(-1, 0, 0, 1)[dat$i]
    expect_true(binary_design_separated(design, dat$outcome))
})

test_that("complete separation by continuous covariates is reported as separation", {
    for (seed in c(1, 5, 6, 7, 11)) {
        set.seed(seed)
        dat <- data.frame(
            visit = factor("v"),
            group = factor(rep(c("P", "A"), 20)),
            x = rnorm(40),
            z = rnorm(40)
        )
        dat$outcome <- as.integer(dat$x + dat$z > 0)
        design <- model.matrix(~ group + x + z, dat)
        expect_true(binary_design_separated(
            scale_binary_design(design),
            dat$outcome
        ))
        expect_error(
            binary_logistic(dat, set_vars(covariates = c("x", "z"))),
            "under separation"
        )
    }
})
