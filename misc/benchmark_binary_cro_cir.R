# From the repository root: Rscript misc/benchmark_binary_cro_cir.R
pkgload::load_all(helpers = FALSE, quiet = TRUE)
fixture <- readRDS("tests/testthat/fixtures/binary-trial-reference.rds")
Y <- fixture$Y
trial <- expand.grid(
  subjid = factor(seq_len(nrow(Y))),
  visit = factor(colnames(Y), levels = colnames(Y))
)
trial$group <- factor(fixture$arm[as.integer(trial$subjid)],
                      levels = 1:2, labels = c("Placebo", "Active"))
trial$outcome <- as.vector(Y)
last_on <- apply(!is.na(Y), 1L, function(observed) max(which(observed)))
off <- which(last_on < ncol(Y))
ice <- data.frame(subjid = levels(trial$subjid)[off],
                  visit = colnames(Y)[last_on[off] + 1L], strategy = "CIR")
vars <- set_vars(covariates = "group * visit")
workers <- if (.Platform$OS.type == "windows") 1L else 4L

fit_stan <- function() {
  set.seed(20261026)
  draws(
    trial, ice, vars = vars, outcome = "binary", quiet = TRUE,
    method = method_bayes(
      same_cov = FALSE, n_samples = 2000L,
      control = control_bayes(warmup = 750L, chains = 4L, cores = workers,
                              thin = 1L, seed = 20261026L, init = 0,
                              control = list(adapt_delta = 0.995, max_treedepth = 12L))
    )
  )
}

# Cell order follows the fixture. Both samplers feed the same imputation design.
cell_design <- function(spec) {
  cells <- expand.grid(visit = levels(trial$visit), group = levels(trial$group))
  binary_design_matrix(cells, spec)
}

stan_parameters <- function(fit) {
  design <- cell_design(fit$binary_design)
  coefficients <- sprintf("beta[%d]", 1:10)
  correlations <- sprintf("rho[%d,%d]", rep(1:2, each = 10L), rep(1:10, 2L))
  x <- as.array(fit$fit, pars = c("beta", "rho"))[, , c(coefficients, correlations)]
  for (chain in seq_len(dim(x)[2])) {
    x[, chain, coefficients] <- x[, chain, coefficients] %*% t(design)
  }
  dimnames(x)[[3]] <- fixture$reference$variable
  x
}

make_pm_draws <- function(arms, m, seed) {
  ld <- longDataConstructor$new(trial, vars)
  ld$set_strategies(ice)
  model <- prepare_mcmc_design(ld, "binary")
  design <- cell_design(model$binary_design)
  groups <- levels(trial$group)
  set.seed(seed)
  # A joint sample from each independent arm keeps its means paired with its correlations.
  chosen <- lapply(arms, function(arm) {
    p <- posterior::as_draws_matrix(posterior::as_draws_array(arm$draws))
    as.matrix(p)[sample.int(nrow(p), m), , drop = FALSE]
  })
  means <- cbind(chosen[[1]][, 1:5], chosen[[2]][, 1:5])
  beta <- t(solve(design, t(means)))
  stopifnot(max(abs(beta %*% t(design) - means)) < 1e-12)
  samples <- lapply(seq_len(m), function(i) {
    correlations <- lapply(chosen, function(arm) {
      R <- diag(ncol(Y))
      R[lower.tri(R)] <- arm[i, 6:15]
      R + t(R) - diag(ncol(Y))
    })
    sample_single(ids = ld$ids, beta = beta[i, ], sigma = setNames(correlations, groups))
  })
  as_draws(
    method = method_bayes(same_cov = FALSE, n_samples = m), samples = sample_list(samples),
    data = ld, formula = ld$formula, outcome = "binary", binary_design = model$binary_design
  )
}

summarise_parameters <- function(draws, backend, seed, seconds, divergences = NA_integer_,
                                 depth_hits = NA_integer_) {
  s <- as.data.frame(posterior::summarise_draws(
    posterior::as_draws_array(draws), "mean", "sd", "mcse_mean", "rhat", "ess_bulk", "ess_tail",
    lower = function(x) unname(quantile(x, 0.025)), upper = function(x) unname(quantile(x, 0.975))
  ))
  data.frame(backend, seed, fit_seconds = seconds, divergences, depth_hits, s)
}

run_cir <- function(fit, backend, fit_seed, imputation_seed) {
  set.seed(imputation_seed)
  imp <- impute(fit, references = c(Placebo = "Placebo", Active = "Placebo"))
  # Each completed record must preserve the original observed data.
  for (i in seq_along(imp$imputations)) {
    completed <- extract_imputed_dfs(imp, index = i, idmap = TRUE)[[1]]
    ids <- as.integer(attr(completed, "idmap")[as.character(completed$subjid)])
    visit <- match(completed$visit, colnames(Y))
    observed <- Y[cbind(ids, visit)]
    keep <- !is.na(observed)
    stopifnot(length(observed) == length(Y), !anyDuplicated(cbind(ids, visit), MARGIN = 1),
              all(completed$outcome %in% 0:1), sum(keep) == sum(!is.na(Y)),
              all(completed$outcome[keep] == observed[keep]))
  }
  do.call(rbind, lapply(c("ml", "firth"), function(method) {
    analysis <- analyse(imp, binary_logistic, vars = set_vars(), visits = "week8", method = method)
    param <- "log_odds_ratio_week8"
    pooled <- pool(analysis)
    odds <- pooled$transformed_pars[[param]]
    log_odds <- vapply(analysis$results, function(x) x[[param]]$est, numeric(1))
    m <- length(log_odds)
    data.frame(backend, fit_seed, imputation_seed, imputations = m, analysis = method,
               odds_ratio = odds$est, lower_95 = unname(odds$ci[1]), upper_95 = unname(odds$ci[2]),
               log_odds_ratio = pooled$pars[[param]]$est,
               conditional_mi_mcse_log_or = sd(log_odds) / sqrt(m))
  }))
}

compare_cro <- function(stan, stan_seconds) {
  pilot <- new.env()
  sys.source("misc/benchmark_binary_pseudo_marginal.R", envir = pilot)
  stan_seed <- 20261026L
  m <- 1000L
  diagnostics <- do.call(rbind, stan$diagnostics)
  stan_summary <- summarise_parameters(
    stan_parameters(stan), "RStan NUTS", stan_seed, stan_seconds,
    sum(diagnostics[, "divergent__"]), sum(diagnostics[, "treedepth__"] >= 12L)
  )
  set.seed(3819L)
  stan$samples <- sample_list(stan$samples[sample.int(length(stan$samples), m)])
  stan$method$n_samples <- m
  endpoints <- list(run_cir(stan, "RStan NUTS", stan_seed, 4100L))
  params <- list(stan_summary)
  seeds <- c(20261202L, 87411L)
  for (j in seq_along(seeds)) {
    seed <- seeds[j]
    elapsed <- system.time(arms <- lapply(1:2, pilot$fit_cro_arm, seed = seed))[["elapsed"]]
    params[[j + 1L]] <- do.call(rbind, lapply(arms, function(arm) {
      summarise_parameters(arm$draws[, , 1:15], "Pseudo-marginal MH", seed, elapsed)
    }))
    fit <- make_pm_draws(arms, m, 3819L + j)
    endpoints[[j + 1L]] <- run_cir(fit, "Pseudo-marginal MH", seed, 4100L + j)
  }
  params <- do.call(rbind, params)
  ref <- stan_summary[match(params$variable, stan_summary$variable), ]
  params$difference_from_stan_in_mcse <- ifelse(params$backend == "RStan NUTS", NA_real_,
    (params$mean - ref$mean) / sqrt(params$mcse_mean^2 + ref$mcse_mean^2))
  dir.create("local", showWarnings = FALSE, recursive = TRUE)
  write.csv(params, "local/benchmark_binary_cro_posterior_results.csv", row.names = FALSE, na = "")
  write.csv(do.call(rbind, endpoints), "local/benchmark_binary_cro_cir_results.csv", row.names = FALSE)
}

if (sys.nframe() == 0L) {
  stan_seconds <- system.time(stan <- fit_stan())[["elapsed"]]
  compare_cro(stan, stan_seconds)
}
