# Run from the repository root with Rscript misc/benchmark_binary_rotation.R.
production <- readLines("inst/stan/binary_model.stan")
end <- match("  // Log weight of the observed signs for one subject at fixed v.", production)
stopifnot(!is.na(end))
prototype <- readLines("misc/benchmark_binary_rotation.stan")
model <- rstan::stan_model(model_code = paste(
    c(production[seq_len(end - 1L)], "}", prototype), collapse = "\n"
))

# Counts correspond to (++), (+-), (-+), (--).
cases <- list(
    positive = list(mu = c(0, 0), counts = c(20, 1, 0, 19)),
    negative = list(mu = c(0, 0), counts = c(1, 20, 19, 0)),
    balanced = list(mu = c(0, 0), counts = rep(10, 4)),
    unequal_positive = list(mu = c(-0.4, 0.7), counts = c(13, 1, 17, 9)),
    unequal_negative = list(mu = c(-0.4, -0.7), counts = c(1, 13, 9, 17))
)
patterns <- cbind(c(1L, 1L, -1L, -1L), c(1L, -1L, 1L, -1L))
posterior_mean <- function(case) {
    loglik <- function(rho) {
        used <- which(case$counts > 0)
        prob <- vapply(used, function(j) {
            signs <- patterns[j, ]
            r <- rho * prod(signs)
            as.numeric(mvtnorm::pmvnorm(
                upper = signs * case$mu, corr = matrix(c(1, r, r, 1), 2)
            ))
        }, numeric(1))
        sum(case$counts[used] * log(prob))
    }
    likelihood <- function(x) exp(vapply(x, loglik, numeric(1)) - loglik(0))
    denom <- integrate(likelihood, -1, 1, rel.tol = 1e-9)$value
    integrate(function(x) x * likelihood(x) / denom, -1, 1,
              abs.tol = 1e-10)$value
}

run_fit <- function(case, method, seed, truth) {
    signs <- patterns[rep(1:4, case$counts), ]
    start <- proc.time()[["elapsed"]]
    fit <- rstan::sampling(
        model, data = list(N = nrow(signs), sign1 = signs[, 1],
                           sign2 = signs[, 2], mu = case$mu, method = method),
        pars = "rho", chains = 4, cores = 4, seed = seed, iter = 800,
        warmup = 400, refresh = 0, control = list(adapt_delta = 0.95)
    )
    seconds <- proc.time()[["elapsed"]] - start
    draws <- as.array(fit, pars = "rho")[, , 1]
    sampler <- do.call(rbind, rstan::get_sampler_params(fit, inc_warmup = FALSE))
    data.frame(
        method = c("exact", "sequential", "shared", "difference")[method + 1L],
        seed, seconds, divergences = sum(sampler[, "divergent__"]),
        depth_hits = sum(sampler[, "treedepth__"] >= 10),
        rhat = posterior::rhat(draws),
        error_mcse = (mean(draws) - truth) / posterior::mcse_mean(draws),
        bulk_ess_sec = posterior::ess_bulk(draws) / seconds,
        tail_ess_sec = posterior::ess_tail(draws) / seconds
    )
}
for (name in names(cases)) {
    case <- cases[[name]]
    truth <- posterior_mean(case)
    methods <- if (all(case$mu == 0)) 0:3 else 1:3
    for (seed in c(731L, 149L)) {
        for (method in methods) {
            result <- run_fit(case, method, seed, truth)
            write.table(cbind(case = name, truth, result), row.names = FALSE,
                        col.names = FALSE, quote = FALSE, sep = ",")
        }
    }
}
