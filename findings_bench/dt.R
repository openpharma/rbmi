source("/tmp/opencode/bench/setup.R")
for (n in c(500, 1500)) {
d <- make_data(n)
dr <- draws(d$data, d$data_ice, vars, method_condmean(n_samples = 2), quiet = TRUE)
im <- impute(dr, references = c("Control" = "Control", "Intervention" = "Control"))
t1 <- system.time(dt <- delta_template(im, delta = rep(1, 6), dlag = c(1, rep(0, 5))))[[3]]
t2 <- system.time(ld <- longDataConstructor$new(d$data, vars))[[3]]
t3 <- system.time(ld$set_strategies(d$data_ice))[[3]]
cat(sprintf("N=%d delta_template %.2fs  longDataConstructor %.2fs  set_strategies %.2fs\n", 2 * n, t1, t2, t3))
}
