source("/tmp/opencode/bench/setup.R")
d <- make_data(500)
dr <- draws(d$data, d$data_ice, vars, method_condmean(n_samples = 20), quiet = TRUE)
im <- impute(dr, references = c("Control" = "Control", "Intervention" = "Control"))
dt <- delta_template(im, delta = rep(1, 6), dlag = c(1, rep(0, 5)))
R <- 20
tt <- function(label, expr) {
    e <- substitute(expr)
    x <- system.time(for (i in 1:R) eval(e, globalenv()))[[3]] / R
    cat(sprintf("%-45s %8.2f ms\n", label, x * 1000))
}
imp1 <- im$imputations[[2]]
tt("validate(imputations) [x2 in analyse]", validate(im))
tt("extract_imputed_df (no delta)", dat <- extract_imputed_df(imp1, im$data, NULL))
tt("  ld$get_data(imputation)", im$data$get_data(imp1, idmap = TRUE))
tt("extract_imputed_df (delta)", extract_imputed_df(imp1, im$data, dt))
dat <- extract_imputed_df(imp1, im$data, NULL)
tt("ancova (6 visits)", ancova(dat, vars_an))
d1 <- dat[dat$visit == "1", ]
tt("  ancova_single (1 visit)", ancova_single(d1, "outcome", "group", vars_an$covariates))
d2 <- d1; d2$rbmiGroup <- d2$group
tt("    lm()", mod <- lm(outcome ~ outcome_bl + sex + region + age + group, data = d1))
mod <- lm(outcome ~ outcome_bl + sex + region + age + group, data = d1)
tt("    lsmeans x1", lsmeans(mod, group = "Control"))
tt("    vcov(mod)", vcov(mod))
Rprof("/tmp/opencode/bench/an.prof", interval = 0.01)
an <- analyse(im, vars = vars_an, delta = dt)
an <- analyse(im, vars = vars_an, delta = dt)
Rprof(NULL)
s <- summaryRprof("/tmp/opencode/bench/an.prof")
print(head(s$by.total, 45))
