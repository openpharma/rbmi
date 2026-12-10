source("/tmp/opencode/bench/setup.R")
source("/tmp/opencode/bench/fast_us.R")
args <- commandArgs(TRUE)
n <- as.integer(args[1])
d <- make_data(n)
ld <- longDataConstructor$new(d$data, vars)
ld$set_strategies(d$data_ice)
set.seed(1)
idl <- replicate(6, ld$sample_ids(), simplify = FALSE)
mk <- function(ids) {
    dat <- ld$get_data(ids, mnar.rm = TRUE, na.rm = TRUE)
    mdf <- as_model_df(dat, ld$formula)
    as_mmrm_df(mdf[, -1], mdf[, 1], dat$visit, dat$id)
}
dms <- c(list(mk(ld$ids)), lapply(idl, mk))
frm <- as_mmrm_formula(dms[[1]], "us")
k <- 6
# grad check
vn <- grep("^V", names(dms[[1]]), value = TRUE)
X <- as.matrix(dms[[1]][vn]); ss <- suff_stats(X, dms[[1]]$outcome, dms[[1]]$visit, dms[[1]]$subjid, k)
th <- rnorm(21, 0, 0.3)
g <- attr(us_obj(th, ss, k, ncol(X), TRUE, TRUE), "gradient")
gn <- sapply(1:21, function(j) { e <- rep(0, 21); e[j] <- 1e-6; (us_obj(th + e, ss, k, ncol(X)) - us_obj(th - e, ss, k, ncol(X))) / 2e-6 })
cat("grad check max abs err:", max(abs(g - gn)), "\n")
cat("suff_stats ms:", system.time(for (i in 1:5) suff_stats(X, dms[[1]]$outcome, dms[[1]]$visit, dms[[1]]$subjid, k))[[3]] / 5 * 1000,
    " fn+grad ms:", system.time(for (i in 1:50) us_obj(th, ss, k, ncol(X), TRUE, TRUE))[[3]] / 50 * 1000, " patterns:", length(ss), "\n")
for (reml in c(TRUE, FALSE)) {
    t_std <- system.time(r_std <- lapply(dms, function(x) mmrm::mmrm(frm, x, reml = reml, n_cores = 1, accept_singular = FALSE)))[[3]] / length(dms)
    t_new <- system.time(r_new <- lapply(dms, fit_us_fast, k = k, reml = reml))[[3]] / length(dms)
    db <- max(sapply(seq_along(dms), function(i) max(abs(coef(r_std[[i]]) - r_new[[i]]$beta))))
    ds <- max(sapply(seq_along(dms), function(i) max(abs(unname(VarCorr(r_std[[i]])) - r_new[[i]]$sigma) / abs(unname(VarCorr(r_std[[i]]))))))
    cat(sprintf("N=%d REML=%s  mmrm=%.0fms  pureR-suffstat=%.1fms  speedup=%.1fx  max|dbeta|=%.2e max rel dSigma=%.2e conv=%s iters=%s\n",
        2 * n, reml, t_std * 1000, t_new * 1000, t_std / t_new, db, ds,
        paste(sapply(r_new, `[[`, "conv"), collapse = ""), paste(sapply(r_new, function(z) z$counts[1]), collapse = ",")))
}

# objective of mmrm solution under our objective (REML), lower is better
fobj <- function(i) {
  S <- unname(VarCorr(r_std[[i]])); L <- t(chol(S)); diag(L) <- log(diag(L))
  c(mmrm = us_obj(L[lower.tri(L, diag = TRUE)], r_new[[i]]$ss, k, r_new[[i]]$p, FALSE)[1], ours = r_new[[i]]$f)
}
print(t(sapply(seq_along(dms), fobj)), digits = 12)
