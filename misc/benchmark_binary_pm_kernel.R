# Run from the repository root. Both block evaluators use identical locations,
# parameters, shifts and points. All timings exclude compilation and sampler setup.
pkgload::load_all(helpers = FALSE, quiet = TRUE)
source("misc/binary_pseudo_marginal.R")

mvtnorm_block <- function(mu, signs, L, points, shifts) {
    if (min(diag(L)) <= .Machine$double.eps) {
        return(binary_pm_block(mu, signs, L, points, shifts))
    }
    k <- nrow(L)
    n <- ncol(shifts)
    m <- ncol(points)
    s <- matrix(signs, k, n)
    w <- points[seq_len(k - 1L), rep(seq_len(m), n), drop = FALSE] +
        shifts[, rep(seq_len(n), each = m), drop = FALSE]
    chol <- mvtnorm::ltMatrices(matrix(L[lower.tri(L, diag = TRUE)], ncol = 1L), diag = TRUE)
    value <- mvtnorm::lpmvnorm(
        ifelse(s == 1, 0, -Inf), ifelse(s == 1, Inf, 0), mean = matrix(mu, k, n),
        chol = chol, w = w - floor(w), M = m, tol = .Machine$double.xmin, logLik = FALSE
    )
    # lpmvnorm's ordinary-scale quantiles can reach an endpoint in the tails.
    # Use the same stable kernel for those patients in both full fit timings.
    for (i in which(!is.finite(value) | value < -28)) {
        rows <- (i - 1L) * k + seq_len(k)
        value[i] <- binary_pm_block(mu[rows], signs[rows], L, points, shifts[, i, drop = FALSE])
    }
    sum(value)
}

fixture <- readRDS("tests/testthat/fixtures/binary-trial-reference.rds")
y <- fixture$Y
dat <- expand.grid(id = seq_len(nrow(y)), visit = factor(colnames(y), levels = colnames(y)))
dat$group <- factor(fixture$arm[dat$id])
dat$response <- as.vector(y)
X <- model.matrix(~ 0 + interaction(visit, group), dat)
pack <- function(same) prepare_stan_data_binary(X, dat$id, dat$visit, dat$response, dat$group,
                                               method_bayes(same_cov = same))
set.seed(9127)
bench <- lapply(c(TRUE, FALSE), function(shared) {
    prepared <- pack(shared)
    cpp <- pm_binary_model(prepared)
    reference <- pm_binary_model(prepared, kernel = mvtnorm_block)
    # Evaluate a correlated interior state with all patients' design rows.
    theta <- c(fixture$reference$mean_stan[1:10], rep(0.35, cpp$size - 10))
    shifts <- replicate(8L, cpp$shifts(TRUE), simplify = FALSE)
    a <- vapply(shifts, function(u) reference$log_target(theta, u), numeric(1))
    b <- vapply(shifts, function(u) cpp$log_target(theta, u), numeric(1))
    err <- max(abs(a - b))
    stopifnot(err < 1e-9)
    engines <- list(mvtnorm = reference, Rcpp = cpp)
    do.call(rbind, lapply(seq_len(3L), function(round) {
        order <- if (round %% 2L) names(engines) else rev(names(engines))
        do.call(rbind, lapply(order, function(engine) {
            target <- engines[[engine]]$log_target
            n_eval <- 200L
            elapsed <- system.time(for (i in seq_len(n_eval)) {
                target(theta, shifts[[(i - 1L) %% length(shifts) + 1L]])
            })[["elapsed"]]
            data.frame(shared, engine, round, evaluations = n_eval,
                       milliseconds = 1000 * elapsed / n_eval, max_abs_log_target_diff = err)
        }))
    }))
})
output <- do.call(rbind, bench)
write.csv(output, "misc/benchmark_binary_pm_kernel_results.csv", row.names = FALSE)
print(aggregate(milliseconds ~ shared + engine, output, median))

# Time complete joint fits, including proposal fitting and result extraction.
# The cell-mean design permits comparison with the archived Cro posterior.
kernels <- list(mvtnorm = mvtnorm_block, Rcpp = binary_pm_block)
fits <- lapply(names(kernels), function(engine) {
    control <- control_bayes(chains = 4L, cores = if (.Platform$OS.type == "windows") 1L else 4L,
                             warmup = 600L, thin = 4L, seed = 68347L)
    method <- method_bayes(same_cov = FALSE, n_samples = 8000L, control = control)
    backend <- function(...) sample_binary_pm(..., kernel = kernels[[engine]])
    elapsed <- system.time({
        fit <- fit_mcmc("binary", X, dat$response, group = dat$group, subjid = dat$id,
                        visit = dat$visit, method = method, quiet = TRUE, binary_sampler = backend)
    })[["elapsed"]]
    lower <- lower.tri(diag(ncol(y)))
    values <- vapply(seq_along(fit$samples$beta), function(i) {
        c(fit$samples$beta[[i]], unlist(lapply(fit$samples$sigma[[i]], "[", lower)))
    }, numeric(nrow(fixture$reference)))
    a <- aperm(array(values, c(nrow(values), 4L, ncol(values) / 4L)), c(3, 2, 1))
    dimnames(a) <- list(NULL, NULL, fixture$reference$variable)
    s <- posterior::summarise_draws(posterior::as_draws_array(a), "mean", "mcse_mean",
                                    "rhat", "ess_bulk", "ess_tail")
    diff <- (s$mean - fixture$reference$mean_stan) / sqrt(s$mcse_mean^2 + fixture$reference$mcse_stan^2)
    data.frame(engine, elapsed, acceptance = mean(fit$diagnostics$acceptance),
               max_rhat = max(s$rhat), min_bulk_ess_sec = min(s$ess_bulk) / elapsed,
               min_tail_ess_sec = min(s$ess_tail) / elapsed, max_abs_diff_mcse = max(abs(diff)))
})
fits <- do.call(rbind, fits)
write.csv(fits, "misc/benchmark_binary_pm_fit_results.csv", row.names = FALSE)
print(fits)
