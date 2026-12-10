source("/tmp/opencode/bench/setup.R")
set.seed(1)
k <- 6; S <- crossprod(matrix(rnorm(36), 6)) + diag(6)
mu_g <- rnorm(6); mu_r <- rnorm(6); im <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
vals <- c(rnorm(2), NA, NA, NA, NA)
n <- 20000
t1 <- system.time(for (i in 1:n) {
  p <- strategy_JR(list(mu = mu_g, sigma = S), list(mu = mu_r, sigma = S), im)
  cp <- get_conditional_parameters(p, vals)
  impute_outcome(cp)
})[[3]] / n
# pattern-level vectorised: one decomposition per (pattern, sample), all subjects at once
nsub <- 15
MU <- matrix(rnorm(6 * nsub), 6); A <- matrix(rnorm(2 * nsub), 2)
t2 <- system.time(for (i in 1:(n / nsub)) {
  q <- is.na(vals)
  K <- S[q, !q] %*% solve(S[!q, !q])
  Sc <- S[q, q] - K %*% S[!q, q]
  M <- MU[q, ] + K %*% (A - MU[!q, ])
  Z <- t(chol(Sc)) %*% matrix(rnorm(sum(q) * nsub), sum(q)) + M
})[[3]] / n
cat(sprintf("per subject-sample: current core path %.1f us ; pattern-vectorised (%d subj/pattern) %.1f us\n", t1 * 1e6, nsub, t2 * 1e6))
