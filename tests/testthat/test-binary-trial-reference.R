test_that("the Cro trial reproduces the prototype posterior and pooled Week 8 CIR results", {
    skip_if_not(is_extended_test())
    skip_if_not_installed("rstan")
    skip_if_not_installed("TruncatedNormal")
    skip_if_not_installed("brglm2")
    # Strict >50% response from the Cro et al. high-dropout data, with the
    # capped CmdStan summary recorded in misc/design_binary_extension.qmd.
    fixture <- readRDS(test_path("fixtures", "binary-trial-reference.rds"))
    Y <- fixture$Y
    dat <- expand.grid(
        subjid = factor(seq_len(nrow(Y))),
        visit = factor(colnames(Y), levels = colnames(Y))
    )
    dat$group <- factor(
        fixture$arm[as.integer(dat$subjid)],
        levels = 1:2,
        labels = c("Placebo", "Active")
    )
    dat$outcome <- as.vector(Y)

    # As in the prototype, CIR begins at the visit after the last observed response.
    last_on <- apply(!is.na(Y), 1L, function(observed) max(which(observed)))
    off <- which(last_on < ncol(Y))
    ice <- data.frame(
        subjid = levels(dat$subjid)[off],
        visit = colnames(Y)[last_on[off] + 1L],
        strategy = "CIR"
    )
    fit <- draws(
        dat,
        ice,
        vars = set_vars(covariates = "group * visit"),
        outcome = "binary",
        quiet = TRUE,
        method = method_bayes(
            same_cov = FALSE,
            n_samples = 1000,
            # Use a modest increase in the acceptance target to reduce
            # divergences while keeping the reference run affordable.
            control = control_bayes(
                warmup = 750,
                chains = 4,
                cores = 4,
                seed = 20261026,
                init = 0,
                control = list(adapt_delta = .995, max_treedepth = 12)
            )
        )
    )

    # The prototype reports cell means. Transform each chain's treatment-coded
    # coefficients before computing Monte Carlo errors and diagnostics.
    cells <- expand.grid(visit = levels(dat$visit), group = levels(dat$group))
    design <- binary_design_matrix(cells, fit$binary_design)
    posterior <- as.array(fit$fit, pars = c("beta", "rho"))
    beta_names <- sprintf("beta[%d]", seq_len(ncol(design)))
    rho_names <- sprintf("rho[%d,%d]", rep(1:2, each = 10), rep(1:10, 2))
    posterior <- posterior[,, c(beta_names, rho_names), drop = FALSE]
    for (chain in seq_len(dim(posterior)[2])) {
        posterior[, chain, beta_names] <- posterior[, chain, beta_names] %*%
            t(design)
    }
    summary <- rstan::monitor(posterior, warmup = 0, print = FALSE)
    ref <- fixture$reference
    mcse <- sqrt(summary[, "se_mean"]^2 + ref$mcse_stan^2)
    expect_lt(max(abs(summary[, "mean"] - ref$mean_stan) / mcse), 5)
    expect_lt(max(summary[, "Rhat"]), 1.05)
    expect_gt(min(summary[, "n_eff"]), 100)

    set.seed(20261103)
    imp <- impute(fit, references = c(Placebo = "Placebo", Active = "Placebo"))
    # Rounded OR and 95% limits from the prototype's binary-integration-trial
    # table (500 imputations). Allow independent posterior and imputation noise.
    reference <- list(
        ml = c(1.655, 0.862, 3.175),
        firth = c(1.646, 0.859, 3.152)
    )
    for (method in names(reference)) {
        analysis <- analyse(
            imp,
            binary_logistic,
            vars = set_vars(),
            visits = "week8",
            method = method
        )
        odds <- pool(analysis)$transformed_pars$log_odds_ratio_week8
        observed <- c(odds$est, odds$ci)
        expect_length(observed, 3L)
        expect_lt(max(abs(log(observed / reference[[method]]))), 0.08)
    }
})
