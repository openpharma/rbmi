source("/tmp/opencode/bench/setup.R")
args <- commandArgs(TRUE)
meth <- args[1]
d <- make_data(500)
method <- switch(meth, boot = method_condmean(n_samples = 50), approx = method_approxbayes(n_samples = 50))
dr <- draws(d$data, d$data_ice, vars, method, quiet = TRUE)
im <- impute(dr, references = c("Control" = "Control", "Intervention" = "Control"))
dt <- delta_template(im, delta = rep(1, 6), dlag = c(1, rep(0, 5)))
ld <- im$data

# ---------- (a) fast get_data for imputation_df ----------
# Precompute once per longdata (cacheable in the R6 object)
pre <- list(
    idx = ld$indexes, miss = ld$is_missing,
    data = ld$data, outcome = ld$vars$outcome, subjid = ld$vars$subjid
)
fast_get_data <- function(imputation, pre) {
    ids <- vapply(imputation, `[[`, character(1), "id")
    vals <- unlist(lapply(imputation, `[[`, "values"), use.names = FALSE)
    idx <- pre$idx[ids]
    lens <- lengths(idx)
    rows <- unlist(idx, use.names = FALSE)
    miss <- unlist(pre$miss[ids], use.names = FALSE)
    stopifnot(sum(miss) == length(vals))
    out <- pre$data[rows, , drop = FALSE]
    y <- out[[pre$outcome]]
    y[miss] <- vals
    out[[pre$outcome]] <- y
    new_ids <- paste0("new_pt_", seq_along(ids))
    out[[pre$subjid]] <- rep(new_ids, lens)
    rownames(out) <- NULL
    attr(out, "idmap") <- setNames(ids, new_ids)
    out
}
# ---------- (b) fast delta via match ----------
fast_extract <- function(imputation, pre, delta = NULL, vars) {
    dat <- fast_get_data(imputation, pre)
    if (!is.null(delta)) {
        idmap <- attr(dat, "idmap")
        key_d <- paste(delta[[vars$subjid]], delta[[vars$visit]], sep = "\r")
        key_x <- paste(idmap[dat[[vars$subjid]]], dat[[vars$visit]], sep = "\r")
        m <- match(key_x, key_d)
        dv <- delta$delta[m]
        dv[is.na(dv)] <- 0
        dat[[vars$outcome]] <- dat[[vars$outcome]] + dv
    }
    attr(dat, "idmap") <- NULL
    dat
}

# ---------- (c) lean ANCOVA (2+ arms, counterfactual weights, no group interactions) ----------
fast_ancova <- function(data, vars) {
    frm <- as_simple_formula(vars$outcome, c(vars$covariates, vars$group))
    res <- list()
    for (v in unique(data[[vars$visit]])) {
        dv <- data[data[[vars$visit]] == v, , drop = FALSE]
        mf <- model.frame(frm, dv)
        X <- model.matrix(attr(mf, "terms"), mf)
        y <- model.response(mf)
        q <- qr(X)
        beta <- qr.coef(q, y)
        rdf <- nrow(X) - q$rank
        s2 <- sum(qr.resid(q, y)^2) / rdf
        XtXi <- chol2inv(qr.R(q))[order(q$pivot), order(q$pivot)]
        V <- s2 * XtXi
        lev <- levels(dv[[vars$group]])
        gcols <- grep(paste0("^", vars$group), colnames(X))
        cm <- colMeans(X)
        D <- sapply(seq_along(lev), function(g) {
            x <- cm
            x[gcols] <- as.numeric(seq_along(lev)[-1] == g)
            x
        })
        lab <- c("ref", "alt", if (length(lev) > 2) paste0("alt", 2:(length(lev) - 1)))
        ct <- D[, 2] - D[, 1]
        res[[paste0("trt_", v)]] <- list(est = sum(ct * beta), se = sqrt(drop(ct %*% V %*% ct)), df = rdf)
        for (g in seq_along(lev)) {
            res[[paste0("lsm_", lab[g], "_", v)]] <- list(est = sum(D[, g] * beta), se = sqrt(drop(D[, g] %*% V %*% D[, g])), df = rdf)
        }
    }
    res
}

R <- 20
tt <- function(label, expr) {
    e <- substitute(expr)
    x <- system.time(for (i in 1:R) eval(e, globalenv()))[[3]] / R
    cat(sprintf("%-45s %8.2f ms\n", label, x * 1000))
    invisible(x)
}
imp1 <- im$imputations[[2]]
a <- extract_imputed_df(imp1, ld, dt); b <- fast_extract(imp1, pre, dt, ld$vars)
cat("extract identical (outcome):", isTRUE(all.equal(a$outcome, b$outcome)), identical(as.character(a$id), as.character(b$id)), "\n")
tt("extract_imputed_df current (delta)", extract_imputed_df(imp1, ld, dt))
tt("extract fast (delta)", fast_extract(imp1, pre, dt, ld$vars))
tt("extract current (no delta)", extract_imputed_df(imp1, ld, NULL))
tt("extract fast (no delta)", fast_extract(imp1, pre, NULL, ld$vars))
r1 <- ancova(a, vars_an); r2 <- fast_ancova(a, vars_an)
cat("ancova max abs diff:", max(abs(unlist(r1[names(r2)]) - unlist(r2))), "\n")
tt("ancova current", ancova(a, vars_an))
tt("ancova lean", fast_ancova(a, vars_an))

# ---------- full analyse comparison ----------
t_cur <- system.time(an <- analyse(im, vars = vars_an, delta = dt))[[3]]
t_new <- system.time(res_new <- lapply(im$imputations, function(x) fast_ancova(fast_extract(x, pre, dt, ld$vars), vars_an)))[[3]]
cat(sprintf("analyse(delta) M=%d: current %.2fs, lean extract+ancova loop %.2fs (%.1fx)\n", length(im$imputations), t_cur, t_new, t_cur / t_new))
mx <- max(abs(unlist(lapply(an$results, function(r) unlist(r[names(res_new[[1]])]))) - unlist(res_new)))
cat("max abs diff vs analyse:", mx, "\n")

# ---------- (d) batched ANCOVA over imputations (only valid when same subjects in every dataset,
# i.e. bayes/approxbayes; or across delta scenarios of a tipping point for any method) ----------
if (meth == "approx") {
    t_b <- system.time({
        base <- fast_get_data(im$imputations[[1]], pre)
        miss <- unlist(pre$miss[ld$ids], use.names = FALSE)
        Y <- vapply(im$imputations, function(x) {
            y <- base$outcome; y[miss] <- unlist(lapply(x, `[[`, "values"), use.names = FALSE); y
        }, numeric(nrow(base)))
        idmap <- attr(base, "idmap")
        key_d <- paste(dt$id, dt$visit, sep = "\r")
        dv <- dt$delta[match(paste(idmap[base$id], base$visit, sep = "\r"), key_d)]
        dv[is.na(dv)] <- 0
        Y <- Y + dv
        frm <- as_simple_formula("outcome", c(vars_an$covariates, "group"))
        out <- list()
        for (v in levels(base$visit)) {
            sel <- base$visit == v
            mf <- model.frame(frm, base[sel, ])
            X <- model.matrix(attr(mf, "terms"), mf)
            q <- qr(X)
            Yv <- Y[sel, , drop = FALSE]
            B <- qr.coef(q, Yv)
            rdf <- nrow(X) - q$rank
            s2 <- colSums(qr.resid(q, Yv)^2) / rdf
            XtXi <- chol2inv(qr.R(q))
            cm <- colMeans(X); gcol <- grep("^group", colnames(X))
            d0 <- cm; d0[gcol] <- 0; d1 <- cm; d1[gcol] <- 1
            ct <- d1 - d0
            out[[v]] <- list(
                trt = drop(ct %*% B), trt_se = sqrt(s2 * drop(ct %*% XtXi %*% ct)),
                lsm_ref = drop(d0 %*% B), lsm_alt = drop(d1 %*% B)
            )
        }
    })[[3]]
    trt1_cur <- sapply(an$results, function(r) r$trt_1$est)
    se1_cur <- sapply(an$results, function(r) r$trt_1$se)
    cat(sprintf("batched ANCOVA for all M=%d: %.3fs (%.0fx vs current analyse); max diff trt=%.2e se=%.2e\n",
        length(im$imputations), t_b, t_cur / t_b, max(abs(out[["1"]]$trt - trt1_cur)), max(abs(out[["1"]]$trt_se - se1_cur))))
}
tt("validate(imputations)", validate(im))
