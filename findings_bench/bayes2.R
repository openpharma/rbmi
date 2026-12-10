source("/tmp/opencode/bench/setup.R")
d <- make_data(500)
for (ns in c(200, 200, 1000)) {
m <- method_bayes(n_samples = ns, control = control_bayes(warmup = 200, thin = 5))
t <- system.time(dr <- draws(d$data, d$data_ice, vars, m, quiet = TRUE))
cat("n_samples", ns, "elapsed", t[[3]], "user", t[[1]], "\n")
}
t3 <- system.time(im <- impute(dr, references = c("Control" = "Control", "Intervention" = "Control")))[[3]]
t4 <- system.time(an <- analyse(im, vars = vars_an))[[3]]
cat("M=1000 impute", t3, " analyse", t4, "\n")
