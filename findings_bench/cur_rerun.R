source("/tmp/opencode/bench/setup.R")
d <- make_data(500)
ns <- asNamespace("rbmi"); orig <- ns$fit_mmrm; times <- c(); unlockBinding("fit_mmrm", ns)
assign("fit_mmrm", function(...) { t <- system.time(r <- orig(...))[[3]]; times <<- c(times, t); r }, envir = ns)
set.seed(42); t0 <- system.time(dr0 <- draws(d$data, d$data_ice, vars, method_condmean(n_samples = 100), quiet = TRUE))[[3]]
cat("total", t0, "\n"); print(summary(times)); print(sort(times, decreasing = TRUE)[1:10])
