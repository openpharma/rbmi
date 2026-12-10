source("/tmp/opencode/bench/setup.R")
d <- make_data(1500)
dr <- draws(d$data, d$data_ice, vars, method_condmean(n_samples = 2), quiet = TRUE)
im <- impute(dr, references = c("Control" = "Control", "Intervention" = "Control"))
fast_tmpl <- function(imputations) {
    ld <- imputations$data; v <- ld$vars; ids <- ld$ids; nv <- length(ld$visits)
    is_mar <- unlist(ld$is_mar, use.names = FALSE)[seq_len(0)]  # placeholder to keep order
    is_mar <- unlist(ld$is_mar[ids], use.names = FALSE)
    is_miss <- unlist(ld$is_missing[ids], use.names = FALSE)
    post <- unlist(ld$is_post_ice[ids], use.names = FALSE)
    strat <- ifelse(is_mar, "MAR", rep(unlist(ld$strategies[ids], use.names = FALSE), each = nv))
    strat[!is_miss] <- NA_character_
    grp <- unlist(lapply(ld$group[ids], as.character), use.names = FALSE)
    df <- data.frame(
        a = factor(rep(ids, each = nv), levels = ids),
        b = factor(rep(ld$visits, length(ids)), levels = ld$visits),
        c = factor(rep(grp, each = nv), levels = levels(ld$group[[1]])),
        is_mar = is_mar, is_missing = is_miss, is_post_ice = post, strategy = strat, delta = 0,
        stringsAsFactors = FALSE)
    names(df)[1:3] <- c(v$subjid, v$visit, v$group)
    df
}
t1 <- system.time(a <- get_delta_template(im))[[3]]
t2 <- system.time(b <- fast_tmpl(im))[[3]]
rownames(a) <- NULL
cat(sprintf("get_delta_template N=3000: current %.2fs vectorised %.3fs  identical=%s\n", t1, t2, isTRUE(all.equal(a, b, check.attributes = FALSE))))
