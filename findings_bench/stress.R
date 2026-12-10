source("findings_bench/setup.R")
source("findings_bench/fast_us.R")
# Stress test: compare failure rates / solution quality of mmrm vs the sufficient-statistics prototype
# on harder data (small n, heavy dropout, extra missingness, highly correlated visits).
args <- commandArgs(TRUE)
n_per_arm <- as.integer(args[1]); n_boot <- as.integer(args[2]); pmiss <- as.numeric(args[3])
set.seed(2024)
time <- c(0, 2, 4, 6, 8, 10, 12)
covRE <- rbind(c(25.0, 6.25), c(6.25, 25.0))
Sigma <- cbind(1, time / 12) %*% covRE %*% rbind(1, time / 12) + diag(0.5^2, nrow = length(time)) # near-singular (corr ~0.99)
muC <- seq(50, 60, length.out = 7); muT <- seq(50, 56, length.out = 7)
pc <- set_simul_pars(mu = muC, sigma = Sigma, n = n_per_arm, prob_ice1 = 0.08, or_outcome_ice1 = 1.1,
    prob_post_ice1_dropout = 0.8, prob_miss = pmiss)
pt <- pc; pt$mu <- muT
dat <- simulate_data(pc, pt, post_ice1_traj = "CIR")
dat <- dat[dat$visit != "0", ]; dat$visit <- factor(as.character(dat$visit), levels = as.character(1:6))
dat$sex <- factor(ifelse(as.integer(dat$id) %% 2 == 0, "M", "F"))
dat$region <- factor(c("EU", "US", "ASIA")[as.integer(dat$id) %% 3 + 1]); dat$age <- 40 + as.integer(dat$id) %% 30
dat$outcome[dat$ind_ice1 == 1] <- NA
cat(sprintf("n=%d/arm, missing=%.0f%%, ", n_per_arm, 100 * mean(is.na(dat$outcome))))
ld <- longDataConstructor$new(dat, vars)
k <- 6
res <- t(sapply(seq_len(n_boot), function(b) {
    ids <- ld$sample_ids()
    dd <- ld$get_data(ids, mnar.rm = TRUE, na.rm = TRUE)
    mdf <- as_model_df(dd, ld$formula)
    dm <- as_mmrm_df(mdf[, -1], mdf[, 1], dd$visit, dd$id)
    # mmrm via rbmi's own wrapper (includes fallback optimisers + convergence checks)
    f0 <- fit_mmrm(mdf[, -1], mdf[, 1], dd$id, dd$visit, dd$group, "us", TRUE, TRUE)
    f1 <- tryCatch(fit_us_fast(dm, k = k, reml = TRUE), error = function(e) list(conv = 99))
    chk_fail <- f1$conv != 0
    if (!chk_fail) {
        ev <- eigen(f1$sigma, symmetric = TRUE, only.values = TRUE)$values
        H <- tryCatch(stats::optimHess(f1$theta, function(th) as.numeric(us_obj(th, f1$ss, k, f1$p)),
            function(th) attr(us_obj(th, f1$ss, k, f1$p, grad = TRUE), "gradient")), error = function(e) NA)
        hev <- if (all(is.finite(H))) eigen(H, symmetric = TRUE, only.values = TRUE)$values else -1
        chk_fail <- min(ev) / max(ev) < 1e-8 || min(hev) <= 1e-8 * max(abs(hev))
    }
    rank_def <- qr(as.matrix(mdf[, -1]))$rank < ncol(mdf) - 1
    obj0 <- NA
    if (!f0$failed && f1$conv != 99) {
        L <- tryCatch(t(chol(f0$sigma[[1]])), error = function(e) NULL)
        if (!is.null(L)) { diag(L) <- log(diag(L)); obj0 <- us_obj(L[lower.tri(L, diag = TRUE)], f1$ss, k, f1$p, TRUE) }
    }
    c(mmrm_fail = f0$failed, fast_fail = f1$conv != 0, chk_fail = chk_fail, rank_def = rank_def,
      obj_mmrm = as.numeric(obj0), obj_fast = if (f1$conv == 99) NA else f1$f)
}))
d <- res[, "obj_mmrm"] - res[, "obj_fast"]
ok <- !res[, "chk_fail"] & !res[, "mmrm_fail"]
cat(sprintf("  with checks: fast flagged %d | flagged but mmrm ok %d | mmrm failed but fast passed checks %d | passed checks & worse than mmrm by >1e-3: %d\n",
    sum(res[, "chk_fail"]), sum(res[, "chk_fail"] & !res[, "mmrm_fail"]), sum(!res[, "chk_fail"] & res[, "mmrm_fail"]), sum(ok & d < -1e-3, na.rm = TRUE)))
cat(sprintf("boot=%d | rank-deficient X: %d | mmrm failed: %d | fast failed: %d | both ok: %d, fast objective better/equal (<=1e-6): %d, worse by >1e-3: %d (max worse %.2g)\n",
    n_boot, sum(res[, "rank_def"]), sum(res[, "mmrm_fail"]), sum(res[, "fast_fail"]), sum(!is.na(d)),
    sum(d >= -1e-6, na.rm = TRUE), sum(d < -1e-3, na.rm = TRUE), max(c(0, -d), na.rm = TRUE)))
