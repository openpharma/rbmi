source("/tmp/opencode/bench/setup.R")
args <- commandArgs(TRUE)
n <- as.integer(args[1])
d <- make_data(n)
ld <- longDataConstructor$new(d$data, vars)
ld$set_strategies(d$data_ice)
set.seed(1)
idl <- replicate(8, ld$sample_ids(), simplify = FALSE)
mk <- function(ids) {
    dat <- ld$get_data(ids, mnar.rm = TRUE, na.rm = TRUE)
    mdf <- as_model_df(dat, ld$formula)
    as_mmrm_df(mdf[, -1], mdf[, 1], dat$visit, dat$id)
}
dms <- lapply(idl, mk)
dm0 <- mk(ld$ids)
frm <- as_mmrm_formula(dm0, "us")
fit0 <- mmrm::mmrm(frm, dm0, reml = TRUE, n_cores = 1, accept_singular = FALSE)

fast_fit <- function(dm, start = NULL) {
    ctrl <- mmrm::mmrm_control(
        n_cores = 1, accept_singular = FALSE, disable_theta_vcov = TRUE,
        optimizer = "L-BFGS-B",
        start = if (is.null(start)) mmrm::std_start else start
    )
    fit <- suppressMessages(mmrm::fit_mmrm(frm, dm, weights = rep(1, nrow(dm)), reml = TRUE, control = ctrl))
    ob <- fit$tmb_object
    H <- stats::optimHess(fit$theta_est, ob$fn, ob$gr)
    ok <- fit$opt_details$convergence == 0 && all(is.finite(H)) &&
        all(eigen(H, symmetric = TRUE, only.values = TRUE)$values > 0)
    list(fit = fit, ok = ok)
}
std <- function(dm) mmrm::mmrm(frm, dm, reml = TRUE, n_cores = 1, accept_singular = FALSE)

t_std <- system.time(r_std <- lapply(dms, std))[[3]] / length(dms)
t_fast <- system.time(r_fast <- lapply(dms, fast_fit))[[3]] / length(dms)
t_fastw <- system.time(r_fastw <- lapply(dms, fast_fit, start = fit0$theta_est))[[3]] / length(dms)
t_stdw <- system.time(r_stdw <- lapply(dms, function(x) mmrm::mmrm(frm, x, reml = TRUE, n_cores = 1, accept_singular = FALSE, start = fit0$theta_est)))[[3]] / length(dms)
cat(sprintf("N=%d  std=%.0fms  std+warm=%.0fms  fast(noHess,optimHess)=%.0fms  fast+warm=%.0fms\n",
    n * 2, t_std * 1000, t_stdw * 1000, t_fast * 1000, t_fastw * 1000))
db <- max(sapply(seq_along(dms), function(i) max(abs(coef(r_std[[i]]) - r_fastw[[i]]$fit$beta_est))))
ds <- max(sapply(seq_along(dms), function(i) max(abs(VarCorr(r_std[[i]]) - r_fastw[[i]]$fit$cov))))
cat("max |beta diff|", db, " max |sigma diff|", ds, " all ok:", all(sapply(r_fastw, `[[`, "ok")), "\n")
# fresh he cost
ob <- r_fast[[1]]$fit$tmb_object
cat("optimHess ms:", system.time(stats::optimHess(r_fast[[1]]$fit$theta_est, ob$fn, ob$gr))[[3]] * 1000, "\n")
