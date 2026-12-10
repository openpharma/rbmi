source("/tmp/opencode/bench/setup.R")
args <- commandArgs(TRUE)
n <- as.integer(args[1])
d <- make_data(n)
cat("N subjects:", length(unique(d$data$id)), " rows:", nrow(d$data), " missing:", sum(is.na(d$data$outcome)), "\n")

res <- list()
run <- function(label, method, refs = c("Control" = "Control", "Intervention" = "Control")) {
    t_draw <- system.time(dr <- draws(d$data, d$data_ice, vars, method, quiet = TRUE))[[3]]
    t_imp <- system.time(im <- impute(dr, references = refs))[[3]]
    t_an <- system.time(an <- analyse(im, vars = vars_an))[[3]]
    dt <- delta_template(im, delta = rep(1, 6), dlag = c(1, rep(0, 5)))
    t_an_d <- system.time(an2 <- analyse(im, vars = vars_an, delta = dt))[[3]]
    t_pool <- system.time(p <- pool(an))[[3]]
    cat(sprintf("%-28s draws=%7.2f impute=%6.2f analyse=%6.2f analyse+delta=%6.2f pool=%5.2f  (nsamp=%d)\n",
        label, t_draw, t_imp, t_an, t_an_d, t_pool, length(im$imputations)))
    invisible(list(dr = dr, im = im))
}
B <- as.integer(args[2])
run("condmean_boot", method_condmean(n_samples = B))
if (n <= 250) run("condmean_jack", method_condmean(type = "jackknife"))
run("approxbayes", method_approxbayes(n_samples = B))
run("bmlmi", method_bmlmi(B = B / 4, D = 4))
