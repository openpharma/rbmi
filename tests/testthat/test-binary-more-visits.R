test_that("binary sampler diagnostics are available with 12 follow-up visits and heavy dropout", {
    skip_if_not(is_extended_test())
    skip_if_not_installed("rstan")

    set.seed(12090)
    k <- 12L
    n <- 100L
    visits <- seq_len(k)
    sigma <- 0.5^abs(outer(0:k, 0:k, "-"))
    pars_c <- set_simul_pars(qnorm(seq(0.35, 0.50, length.out = k + 1L)), sigma, n)
    pars_t <- set_simul_pars(qnorm(seq(0.35, 0.65, length.out = k + 1L)), sigma, n)
    dat <- simulate_binary_data(pars_c, pars_t, post_ice1_traj = "MAR")

    # Assign outcome-independent monotone dropout with exact totals in each arm.
    n_missing <- round(n * seq(0.05, 0.90, length.out = k))
    dropout_rank <- c(sample.int(n), sample.int(n))
    visit_number <- as.integer(dat$visit) - 1L
    dat$outcome[dropout_rank[dat$id] <= c(0L, n_missing)[visit_number + 1L]] <- NA_integer_
    followup <- droplevels(dat[visit_number > 0L, ])
    observed <- with(followup[!is.na(followup$outcome), ], table(visit, group))
    expect_identical(levels(followup$visit), as.character(visits))
    expect_equal(as.integer(observed), rep(n - n_missing, 2L))

    chains <- 4L
    draws_per_chain <- 1000L
    fit <- draws(
        followup,
        vars = set_vars(subjid = "id", covariates = "group * visit"),
        method = method_bayes(
            same_cov = TRUE,
            prior_beta_sd = 2,
            lkj_eta = 4,
            n_samples = chains * draws_per_chain,
            control = control_bayes(
                warmup = 1000,
                chains = chains,
                cores = chains,
                thin = 2,
                # Start with distinct correlation matrices near the identity.
                init_r = 0.1,
                seed = 12091
            )
        ),
        outcome = "binary",
        quiet = FALSE
    )
    expect_length(fit$samples, chains * draws_per_chain)
    expect_equal(vapply(fit$diagnostics, nrow, integer(1)), rep(draws_per_chain, chains))

    # Recover arm-by-visit probit means from the treatment-coded coefficients.
    cells <- expand.grid(
        visit = levels(followup$visit),
        group = levels(followup$group)
    )
    design <- binary_design_matrix(cells, fit$binary_design)
    posterior <- as.array(fit$fit, pars = c("beta", "rho", "lp__"))
    beta_names <- sprintf("beta[%d]", seq_len(ncol(design)))
    cell_names <- paste(cells$group, cells$visit, sep = "_")
    cell_draws <- array(
        NA_real_,
        c(draws_per_chain, chains, nrow(cells)),
        dimnames = list(NULL, NULL, cell_names)
    )
    for (chain in seq_len(chains)) {
        cell_draws[, chain, ] <- posterior[, chain, beta_names] %*% t(design)
    }
    convergence_stats <- function(draws) {
        # Compute rank-normalized R-hat directly so chains stuck at
        # different values report Inf.
        parameters <- dimnames(draws)[[3L]]
        stats <- vapply(parameters, function(parameter) {
            samples <- draws[, , parameter]
            c(
                Rhat = rstan::Rhat(samples),
                Bulk_ESS = rstan::ess_bulk(samples),
                Tail_ESS = rstan::ess_tail(samples)
            )
        }, numeric(3))
        t(stats)
    }
    parameter_stats <- convergence_stats(posterior)
    cell_stats <- convergence_stats(cell_draws)

    # Stan packs rho in column order. Attribute each pair to its later visit.
    rho_index <- lower.tri(diag(k))
    later_visit <- row(rho_index)[rho_index]
    rho <- parameter_stats[sprintf("rho[1,%d]", seq_along(later_visit)), ]
    by_visit <- data.frame(
        visit = visits,
        pct_missing = 100 * n_missing / n,
        control_observed = observed[, "Control"],
        intervention_observed = observed[, "Intervention"]
    )
    by_visit$cell_max_rhat <- tapply(cell_stats[, "Rhat"], cells$visit, max)[as.character(visits)]
    by_visit$cell_min_bulk_ess <- tapply(cell_stats[, "Bulk_ESS"], cells$visit, min)[as.character(visits)]
    by_visit$cell_min_tail_ess <- tapply(cell_stats[, "Tail_ESS"], cells$visit, min)[as.character(visits)]
    by_visit$rho_max_rhat <- c(NA, tapply(rho[, "Rhat"], later_visit, max))
    by_visit$rho_min_bulk_ess <- c(NA, tapply(rho[, "Bulk_ESS"], later_visit, min))
    by_visit$rho_min_tail_ess <- c(NA, tapply(rho[, "Tail_ESS"], later_visit, min))

    by_chain <- data.frame(
        chain = seq_len(chains),
        divergences = colSums(matrix(rstan::get_divergent_iterations(fit$fit), ncol = chains)),
        max_treedepth_hits = colSums(matrix(rstan::get_max_treedepth_iterations(fit$fit), ncol = chains)),
        unique_log_posterior = apply(posterior[, , "lp__"], 2L, function(x) length(unique(x))),
        ebfmi = rstan::get_bfmi(fit$fit)
    )
    # Report convergence without making its quality a pass/fail criterion.
    cat("\nBinary sampler diagnostics by chain\n")
    print(by_chain, row.names = FALSE, digits = 4)
    cat("\nBinary sampler diagnostics by visit\n")
    print(by_visit, row.names = FALSE, digits = 4)
    cat("\nBinary sampler diagnostics for all retained parameters\n")
    print(parameter_stats, digits = 4)
    cat("\nBinary sampler diagnostics for arm-by-visit probit means\n")
    print(cell_stats, digits = 4)
})
