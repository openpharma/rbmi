# Research backend. Source from the rbmi repository root and pass
# binary_sampler = sample_binary_pm to rbmi:::fit_mcmc(outcome_type = "binary", ...).
Rcpp::sourceCpp("misc/binary_pm_orthant.cpp", env = environment())

pm_binary_model <- function(data, n_points = 64L, kernel = binary_pm_block) {
    stopifnot(length(n_points) == 1L, is.finite(n_points), n_points >= 1,
              n_points == as.integer(n_points))
    D <- data$D
    P <- data$P
    n_cor <- D * (D - 1L) / 2L
    # Fixed predictor scaling only changes the proposal coordinates. The beta
    # prior and the returned draws use the original design and coefficient scale.
    scale <- apply(abs(data$X), 2L, max)
    scale[scale == 0] <- 1
    X <- sweep(data$X, 2L, scale, "/")
    max_k <- max(data$K)
    points <- if (max_k > 1L) {
        t(matrix(qrng::sobol(n_points, d = max_k - 1L), nrow = n_points))
    } else {
        matrix(numeric(), 0L, n_points)
    }
    blocks <- lapply(seq_len(data$B), function(b) {
        k <- data$K[b]
        rows <- data$start[b] - 1L + seq_len(k * data$n_subject[b])
        list(rows = rows, sign = as.numeric(data$sign_y[rows]),
             visit = data$visit[b, seq_len(k)], group = data$cov_group[b],
             n = data$n_subject[b], k = k)
    })
    shifts <- function(random) {
        lapply(blocks, function(b) {
            size <- (b$k - 1L) * b$n
            values <- if (random) runif(size) else rep(0.371, size)
            matrix(values, b$k - 1L, b$n)
        })
    }
    # Row-wise canonical partial correlations for each group.
    rows <- seq_len(D)[-1L]
    powers <- unlist(lapply(rows, function(i) {
        (D + 1 - seq_len(i - 1L)) / 2 + data$lkj_eta - 1
    }))
    unpack <- function(x) {
        beta <- x[seq_len(P)] / scale
        lp <- if (data$beta_sd > 0) sum(dnorm(beta, sd = data$beta_sd, log = TRUE)) else 0
        factors <- vector("list", data$G)
        for (g in seq_len(data$G)) {
            z <- x[P + (g - 1L) * n_cor + seq_len(n_cor)]
            # log(sech(z)) stays finite even when tanh(z) rounds to one.
            log_sd <- log(2) - abs(z) - log1p(exp(-2 * abs(z)))
            lp <- lp + sum(2 * powers * log_sd)
            partial <- tanh(z)
            L <- diag(D)
            start <- 0L
            for (i in rows) {
                pos <- start + seq_len(i - 1L)
                L[i, seq_len(i)] <- c(partial[pos], 1) * exp(c(0, cumsum(log_sd[pos])))
                start <- start + i - 1L
            }
            factors[[g]] <- L
        }
        list(beta = beta, factors = factors, log_prior = lp)
    }
    log_target <- function(x, shifts) {
        if (any(!is.finite(x))) return(-Inf)
        pars <- unpack(x)
        mu <- drop(X %*% x[seq_len(P)])
        total <- pars$log_prior
        for (b in seq_along(blocks)) {
            block <- blocks[[b]]
            if (block$k == 1L) {
                total <- total + sum(pnorm(block$sign * mu[block$rows], log.p = TRUE))
            } else {
                # QR of the selected rows' transpose factors the observed
                # submatrix without squaring a nearly singular Cholesky factor.
                selected <- pars$factors[[block$group]][block$visit, , drop = FALSE]
                R <- qr.R(qr(t(selected), tol = 0))
                L <- t(R * sign(diag(R)))
                if (any(diag(L) <= 0)) return(-Inf)
                total <- total + kernel(mu[block$rows], block$sign, L, points, shifts[[b]])
            }
        }
        total
    }
    list(size = P + data$G * n_cor, log_target = log_target, shifts = shifts,
         unpack = unpack, n_points = n_points)
}

sample_binary_pm <- function(data, control, n_samples, groups, n_points = 64L,
                             kernel = binary_pm_block) {
    if (isTRUE(control$two_step) ||
        length(setdiff(names(control), c("warmup", "thin", "chains", "init", "seed",
                                         "cores", "two_step", "iter", "refresh")))) {
        stop("Use the standard chain controls or wrap sample_binary_pm() to specify n_points.")
    }
    from_zero <- identical(control$init, "0") ||
        (is.numeric(control$init) && length(control$init) == 1L && isTRUE(control$init == 0))
    if (!from_zero && !identical(control$init, "random")) {
        stop("Pseudo-marginal initialisation supports 'auto', 'random' and zero.")
    }
    model <- pm_binary_model(data, n_points, kernel)
    fixed <- model$shifts(FALSE)
    dimension <- model$size
    mode <- optim(rep(0, dimension), function(x) -model$log_target(x, fixed),
                  method = "BFGS", hessian = TRUE)
    if (mode$convergence != 0L || any(!is.finite(mode$hessian))) {
        stop("Could not construct the pseudo-marginal proposal at the posterior mode.")
    }
    # A positive floor only regularises the proposal, including in weakly
    # identified directions. Metropolis still uses the original target.
    curvature <- eigen(mode$hessian, symmetric = TRUE)
    precision <- pmax(curvature$values, max(1, curvature$values) * 1e-8)
    proposal <- sweep(t(curvature$vectors), 1L, sqrt(precision), "/")
    t_df <- 8
    log_proposal <- function(x) {
        distance <- drop(crossprod(curvature$vectors, x - mode$par))
        -(t_df + dimension) / 2 * log1p(sum(precision * distance^2) / t_df)
    }
    set.seed(control$seed)
    seeds <- sample.int(.Machine$integer.max, control$chains)
    n_keep <- ceiling(n_samples / control$chains)
    chain <- function(id) {
        set.seed(seeds[id])
        offset <- function() drop(rnorm(dimension) %*% proposal)
        x <- if (from_zero) numeric(dimension) else mode$par + offset()
        lp <- model$log_target(x, model$shifts(TRUE))
        if (!is.finite(lp)) stop("Non-finite starting likelihood in chain ", id)
        kept <- matrix(NA_real_, n_keep, dimension)
        accepted <- 0L
        for (i in seq_len(control$iter)) {
            if (runif(1) < 0.5) {
                y <- mode$par + offset() / sqrt(rchisq(1, t_df) / t_df)
                ratio <- log_proposal(x) - log_proposal(y)
            } else {
                y <- x + 2.38 / sqrt(dimension) * offset()
                ratio <- 0
            }
            ly <- model$log_target(y, model$shifts(TRUE))
            if (is.finite(ly) && log(runif(1)) < ly - lp + ratio) {
                x <- y
                lp <- ly
                accepted <- accepted + as.integer(i > control$warmup)
            }
            iteration <- i - control$warmup
            if (iteration > 0 && iteration %% control$thin == 0) {
                kept[iteration / control$thin, ] <- x
            }
        }
        list(kept = kept, acceptance = accepted / (control$iter - control$warmup))
    }
    cores <- if (is.null(control$cores) || .Platform$OS.type == "windows") 1L else control$cores
    chains <- parallel::mclapply(seq_len(control$chains), chain, mc.cores = min(cores, control$chains))
    if (any(vapply(chains, inherits, logical(1), "try-error"))) stop("Pseudo-marginal chain failed.")
    # Interleave chains before trimming a sample count indivisible by chains.
    beta <- sigma <- vector("list", n_samples)
    for (i in seq_len(n_samples)) {
        id <- (i - 1L) %% control$chains + 1L
        iteration <- (i - 1L) %/% control$chains + 1L
        pars <- model$unpack(chains[[id]]$kept[iteration, ])
        beta[[i]] <- as.numeric(pars$beta)
        correlations <- lapply(pars$factors, function(L) {
            R <- tcrossprod(L)
            diag(R) <- 1
            R
        })
        sigma[[i]] <- setNames(rep_len(correlations, length(groups)), groups)
    }
    list(samples = list(beta = beta, sigma = sigma), fit = NULL,
         initialisation = attr(control, "initialisation"),
         diagnostics = list(backend = "pseudo_marginal", points = n_points,
                            chain_seeds = seeds, acceptance = vapply(chains, "[[", numeric(1), "acceptance")))
}
