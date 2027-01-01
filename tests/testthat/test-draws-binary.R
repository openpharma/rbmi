test_that("binary draws print a lowercase endpoint type", {
    result <- fixed_binary_draws(binary_trial())

    expect_output(print(result), "Endpoint Type: binary", fixed = TRUE)
})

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

test_that("an additive binary model can use a flat prior with a missing cell", {
    skip_if_not_installed("lpSolve")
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

test_that("binary Stan data carries the LKJ shape for shared and separate matrices", {
    dat <- binary_trial()
    prepared <- prepare_binary_trial(dat, NULL, set_vars())
    fitted <- extract_data_mnar_as_na(prepared$data)
    for (same_cov in c(TRUE, FALSE)) {
        for (eta in list(NULL, 4)) {
            stan <- prepare_stan_data_binary(
                prepared$design,
                fitted$subjid,
                fitted$visit,
                fitted$outcome,
                fitted$group,
                method_bayes(same_cov = same_cov, prior_beta_sd = 2, lkj_eta = eta)
            )
            expect_equal(stan$G, if (same_cov) 1 else 2)
            expect_identical(stan$lkj_eta, if (is.null(eta)) 1 else eta)
            expect_identical(stan$min_eigen, 0)
        }
    }
    stan <- prepare_stan_data_binary(
        prepared$design,
        fitted$subjid,
        fitted$visit,
        fitted$outcome,
        fitted$group,
        method_bayes(prior_beta_sd = 2, min_eigen = 1e-3)
    )
    expect_identical(stan$min_eigen, 1e-3)
})

test_that("binary Stan data packs blocks visit by visit in natural visit order", {
    # Subjects 1, 2 and 4 are observed at v1 and v2, subject 3 at v1 and v3.
    responses <- rbind(
        c(0L, 1L, NA),
        c(1L, 0L, NA),
        c(1L, NA, 0L),
        c(0L, 0L, NA)
    )
    subjid <- rep(1:4, each = 3)
    visit <- factor(rep(c("v1", "v2", "v3"), times = 4))
    group <- factor(rep(c("a", "b"), each = 6))
    outcome <- as.vector(t(responses))
    row_of <- function(subject, visit) (subject - 1L) * 3L + visit
    # The second column numbers the rows, so each design row is recognisable.
    design <- cbind(1, row = seq_along(outcome))
    stan <- prepare_stan_data_binary(
        design,
        subjid,
        visit,
        outcome,
        group,
        method_bayes(prior_beta_sd = 2)
    )
    expect_equal(stan$B, 2L)
    expect_s3_class(stan, "stan_data_binary")
    expect_true(validate(stan))
    invalid <- stan
    invalid$start[2L] <- 1L
    expect_error(validate(invalid), "Invalid Stan Data Object for Binary Outcome")
    invalid <- stan
    invalid$leading[] <- 1L
    expect_error(validate(invalid), "Invalid Stan Data Object for Binary Outcome")
    pair <- which(stan$n_subject == 3L) # subjects 1, 2 and 4
    gap <- which(stan$n_subject == 1L) # subject 3
    expect_equal(stan$visit[pair, 1:2], c(1L, 2L))
    expect_equal(stan$visit[gap, 1:2], c(1L, 3L))
    # Visits 1 and 2 are a leading run 1, ..., K; visits 1 and 3 are not.
    expect_equal(as.vector(stan$leading)[c(pair, gap)], c(1L, 0L))

    # Visit-major order: the block's subjects at v1, then the same subjects at v2.
    rows <- c(row_of(c(1, 2, 4), 1), row_of(c(1, 2, 4), 2))
    block_rows <- stan$start[pair] + seq_along(rows) - 1L
    # design = Q R, and R is kept as attribute beta_to_theta.
    expect_equal(
        unname(stan$Q[block_rows, ] %*% attr(stan, "beta_to_theta")),
        unname(design[rows, ])
    )
    expect_equal(as.vector(stan$sign_y[block_rows]), 2 * outcome[rows] - 1)
    expect_equal(attr(stan, "beta_to_theta") %*% stan$R_inv, diag(2))

    # One auxiliary variable per subject and visit except the block's last:
    # 3 for subjects 1, 2 and 4, and 1 for subject 3.
    n_aux <- as.vector((stan$K - 1L) * stan$n_subject)
    expect_equal(n_aux[c(pair, gap)], c(3L, 1L))
    expect_equal(stan$U, 4L)
    # The second block's auxiliary variables follow the first block's.
    expect_equal(as.vector(stan$v_start), c(1L, 1L + n_aux[1]))
    expect_equal(stan$grainsize, stan$B)
})

test_that("binary blocks are split to balance threads", {
    dat <- binary_trial()
    prepared <- prepare_binary_trial(dat, NULL, set_vars())
    fitted <- extract_data_mnar_as_na(prepared$data)
    stan_data <- function() {
        prepare_stan_data_binary(
            prepared$design,
            fitted$subjid,
            fitted$visit,
            fitted$outcome,
            fitted$group,
            method_bayes(prior_beta_sd = 2)
        )
    }
    single <- stan_data()
    threads <- rstan::rstan_options(threads_per_chain = 4L)
    withr::defer(rstan::rstan_options(threads_per_chain = threads))
    split <- stan_data()
    n_fitted <- sum(single$n_subject)
    expect_lte(max(split$n_subject), ceiling(n_fitted / 32))
    expect_gt(split$B, single$B)
    # The same subjects, rows and auxiliary variables, only cut differently.
    expect_equal(sum(split$n_subject), n_fitted)
    expect_equal(split$R, single$R)
    expect_equal(split$U, single$U)
})

test_that("binary designs map to sampling coordinates and back exactly", {
    set.seed(11)
    n <- 20
    design <- cbind(1, w = rnorm(n, 80, 15), z = rbinom(n, 1, 0.5))
    full <- binary_design_transform(design)
    expect_equal(unname(full$Q %*% full$R), unname(design))
    expect_equal(full$R %*% full$R_inv, diag(3))
    # Orthonormal columns keep theta on the scale of the auxiliary variables.
    expect_equal(unname(crossprod(full$Q)), diag(3))

    # w2 duplicates w and zero is constant, so the design is not of full rank.
    deficient <- cbind(design, w2 = 2 * design[, "w"], zero = 0)
    fallback <- binary_design_transform(deficient)
    expect_equal(unname(fallback$Q %*% fallback$R), unname(deficient))
    expect_equal(fallback$R %*% fallback$R_inv, diag(5))
    # The varying columns w, z and w2 are centred and scaled; the intercept and
    # the zero column are left as they are.
    varying <- c(2, 3, 4)
    expect_equal(unname(colMeans(fallback$Q)[varying]), c(0, 0, 0))
    expect_equal(unname(apply(fallback$Q, 2, sd)[varying]), c(1, 1, 1))
    expect_equal(unname(fallback$Q[, c(1, 5)]), unname(deficient[, c(1, 5)]))
})

test_that("flat binary priors reject complete and quasi-complete separation", {
    skip_if_not_installed("lpSolve")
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

test_that("binary Stan likelihood handles extreme tails and nearly singular correlations", {
    skip_if_not(is_core_test())
    skip_if_not_installed("rstan")
    model <- get_stan_model_binary()
    fixed_fit <- function(sign_y) {
        d <- length(sign_y)
        rstan::sampling(
            model,
            data = list(
                D = d, P = d, G = 1L, R = d, B = 1L, U = d - 1L,
                Q = diag(d), R_inv = diag(d), sign_y = sign_y, K = array(d),
                visit = matrix(seq_len(d), nrow = 1L),
                n_subject = array(1L), start = array(1L),
                v_start = array(1L), cov_group = array(1L),
                leading = array(1L), beta_sd = 2, lkj_eta = 1,
                min_eigen = 0, grainsize = 1L
            ),
            chains = 1, iter = 1, warmup = 0, algorithm = "Fixed_param",
            init = 0, seed = 17, refresh = 0
        )
    }

    # One subject, Q = I, so the latent means are theta. The unconstrained
    # parameters are theta, atanh of the partial correlations and the
    # auxiliary variables v.
    tails <- fixed_fit(c(1, -1))
    mu <- c(40, 24)
    rho <- 0.6
    v <- 40
    q <- c(mu, atanh(rho), v)
    # Visit 1 is a response: p_1 = Phi(40) and u_1 = Phi(v) = Phi(40). Each is
    # 1 - Phi(-40), with Phi(-40) = exp(-804.6) far below double precision, so
    # u_1 p_1 rounds to 1. Its true complement is 1 - u_1 p_1 ~= 2 Phi(-40), so
    # e_1 = -Phi^{-1}(u_1 p_1) = Phi^{-1}(2 Phi(-40)), about -39.98.
    e1 <- qnorm(log(2) + pnorm(-40, log.p = TRUE), log.p = TRUE)
    # Visit 2 is a nonresponse with conditional mean 24 + rho e_1 and sd
    # sqrt(1 - rho^2). log p_1 rounds to 0. Priors: beta ~ N(0, 2^2) and
    # v ~ N(0, 1); LKJ(1) adds 0 for two visits; constants are dropped.
    expected <- pnorm(-(mu[2] + rho * e1) / sqrt(1 - rho^2), log.p = TRUE) -
        sum(mu^2) / (2 * 2^2) - v^2 / 2
    grad <- rstan::grad_log_prob(tails, q, adjust_transform = FALSE)
    expect_true(all(is.finite(grad)))
    expect_equal(attr(grad, "log_prob"), expected, tolerance = 1e-10)

    # Three responses, all means 0 and v = 0, so u_j = 1/2. Partial
    # correlations tanh(10), tanh(9.4), tanh(9.6) are within 1.4e-8 of 1, which
    # leaves visits 2 and 3 with conditional sds of about 9e-5 and 2e-8.
    correlated <- fixed_fit(c(1, 1, 1))
    q <- c(0, 0, 0, 10, 9.4, 9.6, 0, 0)
    grad <- rstan::grad_log_prob(correlated, q)
    expect_true(all(is.finite(grad)))
    # p_1 = 1/2 gives e_1 = -Phi^{-1}(1/4) = 0.67. Divided by those sds, the
    # later conditional means are about 7e3 and 3e7, so p_2 = p_3 = 1 in double
    # precision, also after moving the first mean to 0.4. Only log p_1 and
    # the prior on theta[1] change.
    q[1] <- 0.4
    expect_equal(
        rstan::log_prob(correlated, q) - attr(grad, "log_prob"),
        pnorm(0.4, log.p = TRUE) - log(0.5) - 0.4^2 / (2 * 2^2),
        tolerance = 1e-8
    )
})

test_that("the eigenvalue truncation restricts the LKJ prior and the reported correlations", {
    skip_if_not(is_core_test())
    skip_if_not_installed("rstan")
    model <- get_stan_model_binary()
    eta <- 3
    # Two one-subject blocks with one visit each (visit 1 and visit 2), so the
    # likelihood does not involve the correlation; only the prior does.
    fixed_fit <- function(min_eigen, grainsize = 1L, r = 0.9) {
        rstan::sampling(
            model,
            data = list(
                D = 2L,
                P = 1L,
                G = 1L,
                R = 2L,
                B = 2L,
                U = 0L,
                Q = matrix(1, 2, 1),
                R_inv = diag(1),
                sign_y = c(1, -1),
                K = array(c(1L, 1L)),
                visit = rbind(c(1L, 1L), c(2L, 1L)),
                n_subject = array(c(1L, 1L)),
                start = array(1:2),
                v_start = array(c(1L, 1L)),
                cov_group = array(c(1L, 1L)),
                leading = array(c(1L, 0L)),
                beta_sd = 2,
                lkj_eta = eta,
                min_eigen = min_eigen,
                grainsize = grainsize
            ),
            chains = 1,
            iter = 1,
            warmup = 0,
            algorithm = "Fixed_param",
            init = list(list(
                theta = array(0.3),
                L_Gamma = array(
                    t(chol(matrix(c(1, r, r, 1), 2))),
                    c(1, 2, 2)
                )
            )),
            seed = 17,
            refresh = 0
        )
    }
    for (eps in c(0, 0.3)) {
        # Gamma has off-diagonal r = 0.9; Omega = (1 - eps) Gamma + eps I.
        fit <- fixed_fit(eps)
        expect_equal(
            as.numeric(rstan::extract(fit, "rho")$rho),
            (1 - eps) * 0.9
        )
        # Unconstrained parameters: theta and atanh(r). Without the Jacobian,
        # the prior on r is LKJ(eta) on Omega, det(Omega)^(eta - 1), with
        # det(Omega) = 1 - ((1 - eps) r)^2.
        lp <- function(r) {
            rstan::log_prob(fit, c(0.3, atanh(r)), adjust_transform = FALSE)
        }
        log_det <- function(r) log(1 - ((1 - eps) * r)^2)
        expect_equal(
            lp(0.9) - lp(-0.2),
            (eta - 1) * (log_det(0.9) - log_det(-0.2))
        )
        # Both blocks in one partial sum give the same target as one each.
        expect_equal(
            rstan::log_prob(fixed_fit(eps, 2L), c(0.3, atanh(0.5))),
            rstan::log_prob(fit, c(0.3, atanh(0.5)))
        )
    }
})

test_that("binary initial values map beta to theta and pass the rest through", {
    # theta = R beta with R = [2 1; 0 4].
    beta_to_theta <- rbind(c(2, 1), c(0, 4))
    L <- diag(2)
    expect_equal(
        binary_init_to_theta(
            list(beta = c(1, 1), L_Gamma = L, v = 0.5),
            beta_to_theta
        ),
        list(L_Gamma = L, v = 0.5, theta = c(3, 4))
    )
    values <- list(theta = c(0, 1), L_Gamma = L)
    expect_identical(binary_init_to_theta(values, beta_to_theta), values)
    expect_identical(binary_init_to_theta(list(), beta_to_theta), list())
    expect_error(
        binary_init_to_theta(list(L_Omega = L, rho = 0), beta_to_theta),
        "got `L_Omega`, `rho`"
    )
    expect_error(
        binary_init_to_theta(list(beta = 1, theta = 1), beta_to_theta),
        "not both"
    )
})

test_that("binary initial coefficients are mapped to the sampled coordinates", {
    # theta = R beta with R = [2 1; 0 4].
    stan_data <- structure(list(), beta_to_theta = rbind(c(2, 1), c(0, 4)))
    complete <- function(control) {
        complete_control_bayes_binary(
            method_bayes(n_samples = 2, control = control),
            TRUE,
            stan_data
        )
    }
    control <- complete(control_bayes(
        chains = 2,
        init = list(list(beta = c(1, 1)), list(theta = c(0, 1), v = 0))
    ))
    # beta = (1, 1) gives theta = (2 + 1, 4) = (3, 4); theta and v pass through.
    expect_equal(
        control$init,
        list(list(theta = c(3, 4)), list(theta = c(0, 1), v = 0))
    )
    expect_identical(control$init_r, 0.5)
    expect_identical(complete(control_bayes(init_r = 0.1))$init_r, 0.1)
    init <- complete(control_bayes(init = function(chain_id) {
        list(beta = c(chain_id, 0))
    }))$init
    # Chain 2 starts at beta = (2, 0), that is theta = (2 * 2, 0) = (4, 0).
    expect_equal(init(chain_id = 2), list(theta = c(4, 0)))
    expect_error(
        complete(control_bayes(init = list(list(L_Omega = diag(2))))),
        "got `L_Omega`"
    )
    expect_error(
        complete(control_bayes(init = list(list(beta = 1, theta = 1)))),
        "not both"
    )
})

test_that("binary fits default to adapt_delta = 0.95 and keep user sampler controls", {
    stan_data <- structure(list(), beta_to_theta = diag(1))
    complete <- function(control) {
        complete_control_bayes_binary(
            method_bayes(n_samples = 2, control = control),
            TRUE,
            stan_data
        )$control
    }
    expect_identical(complete(control_bayes()), list(adapt_delta = 0.95))
    expect_identical(
        complete(control_bayes(control = list(max_treedepth = 12))),
        list(max_treedepth = 12, adapt_delta = 0.95)
    )
    expect_identical(
        complete(control_bayes(control = list(adapt_delta = 0.8))),
        list(adapt_delta = 0.8)
    )
})

test_that("Stan returns paired binary coefficients and correlations", {
    skip_if_not(is_core_test())
    skip_if_not_installed("rstan")
    skip_if_not_installed("lpSolve")
    dat <- binary_trial()
    # binary_trial() repeats each response, which pushes the correlations to 1.
    dat$outcome[dat$visit == "late"] <- c(0L, 1L, 1L, 0L, 0L, 1L, 1L, 0L)
    # Under LKJ(1) without truncation these weakly identified correlations can
    # diverge, so only the regularised priors must sample without warnings.
    priors <- list(
        list(min_eigen = 1e-3),
        list(lkj_eta = 2),
        list(lkj_eta = 2, min_eigen = 1e-3)
    )
    for (prior in priors) {
        fit <- expect_no_warning(draws(
            dat,
            vars = set_vars(),
            outcome = "binary",
            quiet = TRUE,
            method = do.call(method_bayes, c(
                prior,
                list(
                    same_cov = FALSE,
                    n_samples = 200,
                    control = control_bayes(
                        warmup = 1000,
                        chains = 2,
                        thin = 5,
                        seed = 731
                    )
                )
            ))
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
                vapply(
                    fit$samples,
                    function(s) s$sigma[[arm]][2, 1],
                    numeric(1)
                ),
                as.numeric(rho[seq_along(fit$samples), g, 1])
            )
        }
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
    skip_if_not_installed("lpSolve")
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
    skip_if_not_installed("lpSolve")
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
