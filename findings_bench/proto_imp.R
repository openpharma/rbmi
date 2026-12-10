source("/tmp/opencode/bench/setup.R")
d <- make_data(500)
dr <- draws(d$data, d$data_ice, vars, method_approxbayes(n_samples = 50), quiet = TRUE)
refs <- c("Control" = "Control", "Intervention" = "Control")
set.seed(1); t0 <- system.time(im0 <- impute(dr, references = refs))[[3]]
ns <- asNamespace("rbmi")
# lean variants: drop per-subject validation/asserts that are re-checked globally anyway
patch <- function(name, f) { unlockBinding(name, ns); assign(name, f, envir = ns) }
patch("impute_outcome", function(conditional_parameters, n_imputations = 1, condmean = FALSE) {
    mu <- conditional_parameters$mu
    if (anyNA(mu) || anyNA(conditional_parameters$sigma)) stop("Sigma or Mu contain missing values")
    if (condmean) return(rep(list(as.vector(mu)), n_imputations))
    S <- conditional_parameters$sigma
    if (length(mu) == 1) return(lapply(seq_len(n_imputations), function(i) rnorm(1, mu, sqrt(S))))
    R <- chol(S)
    lapply(seq_len(n_imputations), function(i) (rnorm(nrow(S)) %*% R) + as.vector(mu))
})
registerS3method("validate", "imputation_list_single", function(x, ...) TRUE, envir = ns)
patch("imputation_list_single", function(imputations, D = 1) {
    x <- list(id = imputations[[1]]$id, imputations = matrix(imputations, ncol = D, byrow = TRUE))
    class(x) <- c("imputation_list_single", "list"); x
})
set.seed(1); t1 <- system.time(im1 <- impute(dr, references = refs))[[3]]
cat(sprintf("impute current %.2fs ; with per-subject asserts/validation stripped %.2fs\n", t0, t1))
cat("identical imputations:", identical(unclass(im0$imputations), unclass(im1$imputations)), "\n")
