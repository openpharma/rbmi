source("/tmp/opencode/bench/setup.R")
d <- make_data(500)
m <- method_bayes(n_samples = 200, control = control_bayes(warmup = 200, thin = 5))
t1 <- system.time(dr <- draws(d$data, d$data_ice, vars, m, quiet = TRUE))[[3]]
cat("bayes draws (first, incl. compile if needed):", t1, "\n")
Rprof("/tmp/opencode/bench/bayes.prof", interval = 0.01)
t2 <- system.time(dr <- draws(d$data, d$data_ice, vars, m, quiet = TRUE))[[3]]
Rprof(NULL)
cat("bayes draws (cached model):", t2, "\n")
s <- summaryRprof("/tmp/opencode/bench/bayes.prof")
print(head(s$by.total, 30))
t3 <- system.time(im <- impute(dr, references = c("Control" = "Control", "Intervention" = "Control")))[[3]]
t4 <- system.time(an <- analyse(im, vars = vars_an))[[3]]
cat("impute", t3, " analyse", t4, "\n")
