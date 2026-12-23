# Run from the repository root with Rscript misc/benchmark_binary_rstan_restart.R
pkgload::load_all(helpers = FALSE, quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
cap <- if (length(args)) as.numeric(args[[1]]) else .005
stopifnot(is.finite(cap), cap > 0)
seed <- if (length(args) >= 2L) as.integer(args[[2]]) else 20261026L
fixture <- readRDS("tests/testthat/fixtures/binary-trial-reference.rds")
Y <- fixture$Y
dat <- expand.grid(
    subject = factor(seq_len(nrow(Y))),
    visit = factor(seq_len(ncol(Y)))
)
dat$group <- factor(fixture$arm[as.integer(dat$subject)])
# Order the cell means within arm to match the recorded prototype.
X <- model.matrix(~ 0 + interaction(visit, group), dat)
stan_data <- prepare_stan_data_binary(
    X,
    dat$subject,
    dat$visit,
    as.vector(Y),
    dat$group,
    method_bayes(same_cov = FALSE)
)
model <- get_stan_model_binary()
#' Run one adaptation and production chain for the trial benchmark
#'
#' @param id Stan chain identifier.
#' @return Production stanfit with coefficient and correlation draws.
#' @noRd
run_chain <- function(id) {
    pilot <- rstan::sampling(
        model,
        data = stan_data,
        chains = 1,
        chain_id = id,
        iter = 1001,
        warmup = 1000,
        save_warmup = FALSE,
        init = "0",
        seed = seed,
        refresh = 0,
        control = list(adapt_delta = .99, max_treedepth = 12)
    )
    state <- rstan::extract(pilot, pars = c("theta", "L_Gamma", "v"))
    init <- list(
        theta = as.vector(state$theta),
        L_Gamma = state$L_Gamma[1, , , ],
        v = as.vector(state$v)
    )
    step <- rstan::get_sampler_params(pilot, FALSE)[[1]][1, "stepsize__"]
    message("Chain ", id, " adapted step ", signif(step, 4))
    # A restart with adaptation off uses the identity metric.
    rstan::sampling(
        model,
        data = stan_data,
        chains = 1,
        chain_id = id,
        iter = 500,
        warmup = 0,
        init = list(init),
        seed = seed + 1L,
        pars = c("beta", "rho"),
        refresh = 0,
        control = list(
            metric = "unit_e",
            adapt_engaged = FALSE,
            stepsize = min(step, cap),
            max_treedepth = 12
        )
    )
}
chains <- parallel::mclapply(1:4, run_chain, mc.cores = 4)
fit <- rstan::sflist2stanfit(chains)
ref <- fixture$reference
parameters <- c(
    ref$variable[1:10],
    sprintf("rho[%d,%d]", rep(1:2, each = 10), rep(1:10, 2))
)
stats <- rstan::summary(fit)$summary[parameters, , drop = FALSE]
print(t(vapply(
    rstan::get_sampler_params(fit, FALSE),
    function(x) {
        c(
            divergences = sum(x[, "divergent__"]),
            depth_hits = sum(x[, "treedepth__"] >= 12),
            step = x[1, "stepsize__"]
        )
    },
    numeric(3)
)))
print(c(
    max_Rhat = max(stats[, "Rhat"]),
    min_ESS = min(stats[, "n_eff"]),
    max_combined_MCSE = max(
        abs(stats[, "mean"] - ref$mean_stan) /
            sqrt(stats[, "se_mean"]^2 + ref$mcse_stan^2)
    )
))
