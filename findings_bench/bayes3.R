source("/tmp/opencode/bench/setup.R")
ns <- asNamespace("rbmi")
.memo <- new.env()
orig <- ns$get_stan_model
unlockBinding("get_stan_model", ns)
assign("get_stan_model", function(covariance, prior_cov) {
    key <- paste(covariance, prior_cov)
    if (is.null(.memo[[key]])) .memo[[key]] <- orig(covariance, prior_cov)
    .memo[[key]]
}, envir = ns)
d <- make_data(500)
for (i in 1:3) {
m <- method_bayes(n_samples = 200, control = control_bayes(warmup = 200, thin = 5))
set.seed(1)
t <- system.time(dr <- draws(d$data, d$data_ice, vars, m, quiet = TRUE))
cat("memoised: elapsed", t[[3]], "user", t[[1]], " beta1:", dr$samples[[1]]$beta[1], "\n")
}
