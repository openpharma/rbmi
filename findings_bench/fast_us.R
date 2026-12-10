# Pure-R REML/ML for unstructured covariance MMRM via sufficient statistics per missingness pattern
# dm: data.frame from as_mmrm_df (V1..Vp, outcome, visit, subjid)
suff_stats <- function(X, y, visit, subjid, k) {
    vi <- as.integer(visit)
    sid <- as.integer(factor(subjid, levels = unique(subjid)))
    # pattern per subject
    pat_key <- tapply(vi, sid, function(v) paste(v, collapse = "."))
    keys <- unique(pat_key)
    p <- ncol(X)
    lapply(keys, function(key) {
        v <- as.integer(strsplit(key, ".", fixed = TRUE)[[1]])
        subj <- which(pat_key == key)
        rows <- which(sid %in% subj)
        # rows sorted by subject then visit (as in rbmi data)
        kp <- length(v)
        np <- length(subj)
        Xs <- X[rows, , drop = FALSE]
        ys <- y[rows]
        pos <- rep(seq_len(kp), np)
        # Cmat: p*p x kp*kp, column (j,l) = vec(X_j' X_l)
        Xl <- lapply(seq_len(kp), function(j) Xs[pos == j, , drop = FALSE])
        Yl <- lapply(seq_len(kp), function(j) ys[pos == j])
        Cmat <- matrix(0, p * p, kp * kp)
        XYmat <- matrix(0, p, kp * kp)
        YY <- matrix(0, kp, kp)
        for (j in seq_len(kp)) for (l in seq_len(kp)) {
            c <- (l - 1) * kp + j
            Cmat[, c] <- crossprod(Xl[[j]], Xl[[l]])
            XYmat[, c] <- crossprod(Xl[[j]], Yl[[l]])
            YY[j, l] <- sum(Yl[[j]] * Yl[[l]])
        }
        list(v = v, n = np, Cmat = Cmat, XYmat = XYmat, YY = YY)
    })
}

theta_to_L <- function(theta, k) {
    L <- matrix(0, k, k)
    L[lower.tri(L, diag = TRUE)] <- theta
    diag(L) <- exp(diag(L))
    L
}

us_obj <- function(theta, ss, k, p, reml = TRUE, grad = FALSE) {
    L <- theta_to_L(theta, k)
    Sigma <- tcrossprod(L)
    A <- numeric(p * p)
    b <- numeric(p)
    yWy <- 0
    ldet <- 0
    Ws <- vector("list", length(ss))
    for (i in seq_along(ss)) {
        s <- ss[[i]]
        S <- Sigma[s$v, s$v, drop = FALSE]
        cS <- chol(S)
        W <- chol2inv(cS)
        Ws[[i]] <- W
        w <- as.vector(W)
        A <- A + as.vector(s$Cmat %*% w)
        b <- b + as.vector(s$XYmat %*% w)
        yWy <- yWy + sum(s$YY * W)
        ldet <- ldet + s$n * 2 * sum(log(diag(cS)))
    }
    A <- matrix(A, p, p)
    cA <- chol(A)
    beta <- backsolve(cA, forwardsolve(t(cA), b))
    Q <- yWy - sum(b * beta)
    f <- ldet + Q + if (reml) 2 * sum(log(diag(cA))) else 0
    if (!grad) return(f)
    Ainv <- chol2inv(cA)
    G <- matrix(0, k, k)
    for (i in seq_along(ss)) {
        s <- ss[[i]]
        kp <- length(s$v)
        W <- Ws[[i]]
        S <- Sigma[s$v, s$v, drop = FALSE]
        bXY <- matrix(crossprod(beta, s$XYmat), kp, kp) # beta' X_j' y_l
        bCb <- matrix(crossprod(s$Cmat, as.vector(tcrossprod(beta))), kp, kp)
        R <- s$YY - bXY - t(bXY) + bCb
        Gw <- -s$n * S + R
        if (reml) Gw <- Gw + matrix(crossprod(s$Cmat, as.vector(Ainv)), kp, kp)
        G[s$v, s$v] <- G[s$v, s$v] - W %*% Gw %*% W
    }
    G <- (G + t(G)) / 2
    dL <- 2 * G %*% L
    dL[upper.tri(dL)] <- 0
    diag(dL) <- diag(dL) * diag(L)
    attr(f, "gradient") <- dL[lower.tri(dL, diag = TRUE)]
    attr(f, "beta") <- beta
    attr(f, "Sigma") <- Sigma
    f
}

fit_us_fast <- function(dm, k, reml = TRUE, start = NULL, ss = NULL) {
    vn <- grep("^V", names(dm), value = TRUE)
    X <- as.matrix(dm[vn])
    p <- ncol(X)
    if (is.null(ss)) ss <- suff_stats(X, dm$outcome, dm$visit, dm$subjid, k)
    if (is.null(start)) {
        res <- lm.fit(X, dm$outcome)$residuals
        M <- matrix(NA_real_, length(unique(dm$subjid)), k)
        M[cbind(as.integer(factor(dm$subjid, levels = unique(dm$subjid))), as.integer(dm$visit))] <- res
        S0 <- cov(M, use = "pairwise.complete.obs")
        S0[is.na(S0)] <- 0
        S0 <- S0 + diag(1e-3 * mean(diag(S0)), k)
        L0 <- tryCatch(t(chol(S0)), error = function(e) diag(sqrt(diag(S0))))
        diag(L0) <- log(diag(L0))
        start <- L0[lower.tri(L0, diag = TRUE)]
    }
    fn <- function(th) tryCatch(as.numeric(us_obj(th, ss, k, p, reml)), error = function(e) Inf)
    gr <- function(th) attr(us_obj(th, ss, k, p, reml, grad = TRUE), "gradient")
    op <- optim(start, fn, gr, method = "BFGS", control = list(maxit = 500, reltol = 1e-12))
    res <- us_obj(op$par, ss, k, p, reml, grad = TRUE)
    list(beta = attr(res, "beta"), sigma = attr(res, "Sigma"), f = as.numeric(res), ss = ss, p = p, conv = op$convergence, counts = op$counts, theta = op$par)
}
