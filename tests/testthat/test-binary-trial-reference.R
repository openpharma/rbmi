test_that("the trial posterior agrees with the recorded prototype", {
    skip_if_not(is_extended_test())
    skip_if_not_installed("rstan")
    # Strict >50% response from the Cro et al. high-dropout data, with the
    # capped CmdStan summary recorded in misc/design_binary_extension.qmd.
    fixture <- readRDS(test_path("fixtures", "binary-trial-reference.rds"))
    Y <- fixture$Y
    dat <- expand.grid(
        subjid = factor(seq_len(nrow(Y))),
        visit = factor(colnames(Y), levels = colnames(Y))
    )
    dat$group <- factor(fixture$arm[as.integer(dat$subjid)], levels = 1:2)
    dat$outcome <- as.vector(Y)
    fit <- draws(dat, vars = set_vars(), outcome = "binary", quiet = TRUE,
        method = method_bayes(same_cov = FALSE, n_samples = 2000, control = control_bayes(
            warmup = 1000, chains = 4, cores = 4, seed = 20261026,
            init = 0, control = list(adapt_delta = .99, max_treedepth = 12)
        )))

    # The prototype orders cell indicators within arm. Match them by design
    # row because R orders the interactions in a different sequence.
    cells <- expand.grid(visit = levels(dat$visit), group = levels(dat$group))
    design <- binary_design_matrix(cells, fit$binary_design)
    beta_names <- sprintf("beta[%d]", max.col(design))
    ref <- fixture$reference
    correlation_names <- sprintf("rho[%d,%d]", rep(1:2, each = 10), rep(1:10, 2))
    names_fit <- c(beta_names, correlation_names)
    summary <- rstan::summary(fit$fit)$summary[names_fit, , drop = FALSE]
    mcse <- sqrt(summary[, "se_mean"]^2 + ref$mcse_stan^2)
    expect_lt(max(abs(summary[, "mean"] - ref$mean_stan) / mcse), 5)
    expect_lt(max(summary[, "Rhat"]), 1.05)
    expect_gt(min(summary[, "n_eff"]), 100)
})
