# From the repository root: Rscript misc/benchmark_binary_pseudo_marginal.R
# Uses the Cro five-visit fixture and writes per-parameter results for both seeds.
# Arm-specific cell means have flat priors and independent LKJ(1) correlations.
library(mvtnorm)
library(qrng)
d <- readRDS("tests/testthat/fixtures/binary-trial-reference.rds")
D <- ncol(d$Y)
lower <- lower.tri(diag(D))
# Change-of-variables exponents from unconstrained partial correlations to Omega.
jac_power <- unlist(lapply(2:D, function(i) (D + 1 - seq_len(i - 1L)) / 2))
net64 <- t(sobol(64L, d = D - 1, randomize = "digital.shift", seed = 21))
net_final <- t(sobol(64L, d = D - 1))
unpack <- function(x) {
  h <- tanh(tail(x, 10))
  L <- diag(D)
  cursor <- 0L
  for (i in 2:D) {
    v <- h[cursor + seq_len(i - 1L)]
    r <- cumprod(c(1, sqrt(1 - v * v)))
    L[i, seq_len(i)] <- c(v, 1) * r
    cursor <- cursor + i - 1L
  }
  list(mu = x[1:D], R = tcrossprod(L), jac = sum(jac_power * log1p(-h * h)))
}
get_blocks <- function(a) {
  y <- d$Y[d$arm == a, , drop = FALSE]
  pattern <- apply(y, 1, paste, collapse = "/")
  keep <- !duplicated(pattern)
  n <- tabulate(match(pattern, pattern[keep]), sum(keep))
  y <- y[keep, , drop = FALSE]
  lapply(split(seq_len(nrow(y)), apply(!is.na(y), 1, paste, collapse = "")), function(ii) {
    j <- rev(which(!is.na(y[ii[1], ])))
    z <- t(y[ii, j, drop = FALSE])
    ids <- rep(seq_along(ii), n[ii])
    list(
      j = j, n = n[ii], lo = ifelse(z == 1, 0, -Inf), hi = ifelse(z == 1, Inf, 0), ids = ids,
      k = length(j), n_ind = length(ids)
    )
  })
}
target <- function(x, blocks, random = FALSE) {
  p <- unpack(x)
  if (!is.finite(p$jac)) {
    return(-Inf)
  }
  val <- vapply(blocks, function(b) {
    mu <- p$mu[b$j]
    if (b$k == 1L) {
      return(sum(b$n * pnorm(ifelse(b$lo == 0, mu, -mu), log.p = TRUE)))
    }
    L <- t(chol(p$R[b$j, b$j]))
    C <- ltMatrices(matrix(L[lower.tri(L, diag = TRUE)], ncol = 1L), diag = TRUE)
    if (!random) {
      # Identical histories share a deterministic orthant estimate during proposal fitting.
      v <- lpmvnorm(
        b$lo, b$hi, mean = mu, chol = C, M = 64,
        w = net64[seq_len(b$k - 1), , drop = FALSE], logLik = FALSE
      )
      return(sum(b$n * v))
    }
    # Expand repeated histories so every patient's shift is independent.
    q <- b$k - 1
    w <- net_final[seq_len(q), rep(seq_len(64), b$n_ind), drop = FALSE] +
      matrix(runif(q * b$n_ind), nrow = q)[, rep(seq_len(b$n_ind), each = 64), drop = FALSE]
    v <- lpmvnorm(
      b$lo[, b$ids, drop = FALSE], b$hi[, b$ids, drop = FALSE],
      mean = mu, chol = C, M = 64, w = w - floor(w),
      logLik = FALSE, tol = .Machine$double.xmin
    )
    # Re-evaluate very small or non-finite orthant weights in log space.
    bad <- which(!is.finite(v) | v < -28)
    for (i in bad) {
      sign_y <- ifelse(b$lo[, b$ids[i]] == 0, 1, -1)
      pts <- w[, (i - 1L) * 64 + seq_len(64), drop = FALSE]
      pts <- pts - floor(pts)
      e <- matrix(0, nrow = b$k, ncol = 64)
      log_weights <- numeric(64)
      for (j in seq_len(b$k)) {
        prev <- seq_len(j - 1L)
        m <- mu[j] + drop(L[j, prev, drop = FALSE] %*% e[prev, , drop = FALSE])
        lm <- pnorm(sign_y[j] * m / L[j, j], log.p = TRUE)
        log_weights <- log_weights + lm
        if (j < b$k) {
          lu <- if (sign_y[j] > 0) log1p(-pts[j, ]) else log(pts[j, ])
          e[j, ] <- -sign_y[j] * qnorm(lm + lu, log.p = TRUE)
        }
      }
      max_log <- max(log_weights)
      v[i] <- max_log + log(mean(exp(log_weights - max_log)))
    }
    sum(v)
  }, numeric(1))
  sum(val) + p$jac
}
# Symmetric random walks alternate randomly with independent t proposals.
# On rejection the chain keeps both the state and its likelihood estimate.
fit_cro_arm <- function(a, seed) {
  start <- proc.time()[["elapsed"]]
  blocks <- get_blocks(a)
  neg <- function(x) tryCatch(-target(x, blocks), error = function(e) Inf)
  fit <- optim(rep(0, 15L), neg, method = "BFGS", hessian = TRUE, control = list(reltol = 1e-9))
  stopifnot(fit$convergence == 0L)
  S <- solve(fit$hessian)
  L <- chol(S)
  chain <- function(id) {
    set.seed(seed + id + 10L * a)
    nt <- 12000L
    x <- drop(rmvt(1, sigma = S, df = 8, delta = fit$par))
    lp <- target(x, blocks, random = TRUE)
    dq <- function(x) dmvt(x - fit$par, sigma = S, df = 8, log = TRUE)
    res <- matrix(0, nt, 17)
    acc <- logical(nt)
    for (i in seq_len(nt)) {
      independent <- runif(1) < 0.5
      if (independent) {
        y <- fit$par + drop(rnorm(15) %*% L) / sqrt(rchisq(1, 8) / 8)
        qratio <- dq(x) - dq(y)
      } else {
        y <- x + 0.6 * drop(rnorm(15) %*% L)
        qratio <- 0
      }
      ly <- target(y, blocks, random = TRUE)
      if (log(runif(1)) < ly - lp + qratio) {
        x <- y
        lp <- ly
        acc[i] <- TRUE
      }
      pars <- unpack(x)
      eigenvalues <- eigen(pars$R, symmetric = TRUE, only.values = TRUE)$values
      res[i, ] <- c(pars$mu, pars$R[lower], tanh(x[15]), min(eigenvalues))
    }
    list(draws = res[501:nt, ], acc = mean(acc))
  }
  workers <- if (.Platform$OS.type == "windows") 1L else 4L
  chains <- parallel::mclapply(1:4, chain, mc.cores = workers)
  draws <- aperm(simplify2array(lapply(chains, "[[", "draws")), c(1, 3, 2))
  ref <- d$reference[c((a - 1) * 5 + 1:5, 10 + (a - 1) * 10 + 1:10), ]
  dimnames(draws) <- list(NULL, NULL, c(ref$variable, "partial_week6_week8", "lambda_min"))
  result <- as.data.frame(posterior::summarise_draws(
    posterior::as_draws_array(draws), "mean", "mcse_mean", "rhat", "ess_bulk", "ess_tail"
  ))
  # The fixture contains reference means and MCSEs for the 15 primary parameters.
  index <- match(result$variable, ref$variable)
  result$reference_mean <- ref$mean_stan[index]
  result$reference_mcse <- ref$mcse_stan[index]
  result$difference_in_mcse <- (result$mean - result$reference_mean) /
    sqrt(result$mcse_mean^2 + result$reference_mcse^2)
  summary <- data.frame(
    seed, arm = c("Placebo", "Active")[a],
    arm_seconds = proc.time()[["elapsed"]] - start,
    acceptance = mean(vapply(chains, "[[", numeric(1), "acc")),
    result
  )
  list(draws = draws, summary = summary)
}

if (sys.nframe() == 0L) {
  results <- lapply(c(20261202L, 87411L), function(seed) {
    arms <- lapply(1:2, fit_cro_arm, seed = seed)
    do.call(rbind, lapply(arms, "[[", "summary"))
  })
  dir.create("local", showWarnings = FALSE, recursive = TRUE)
  output <- "local/benchmark_binary_pseudo_marginal_results.csv"
  write.csv(do.call(rbind, results), output, row.names = FALSE, na = "")
  message("Saved ", output)
}
