# Exercise both backends through the package's internal fit_mcmc() entry point.
# Run from the repository root: Rscript misc/validate_binary_pm_interface.R
pkgload::load_all(helpers = FALSE, quiet = TRUE)
source("misc/binary_pseudo_marginal.R")

set.seed(731)
ids <- seq_len(90)
subject <- data.frame(id = ids, group = factor(rep(c("A", "B", "C"), each = 30)),
                      baseline = rnorm(length(ids)))
dat <- merge(expand.grid(id = ids, visit = factor(1:3)), subject, by = "id")
dat <- dat[order(dat$id, dat$visit), ]
dat$changing <- rnorm(nrow(dat))
X <- model.matrix(~ group + visit + baseline + changing, dat)
mu <- drop(X %*% c(-0.4, .2, .35, -.2, .1, .25, -.25))
latent <- mu + (rnorm(length(ids))[dat$id] + rnorm(nrow(dat))) / sqrt(2)
dat$y <- as.numeric(latent > 0)
dat$y[dat$id %% 5 == 0 & dat$visit == "2"] <- NA
dat$y[dat$id == 1] <- NA
cores <- if (.Platform$OS.type == "windows") 1L else 4L

check_case <- function(label, dat, X, same, beta_sd) {
    results <- lapply(c("Stan", "PM"), function(engine) {
        n <- 4000L
        control <- if (engine == "Stan") {
            control_bayes(chains = 4, cores = cores, warmup = 500, thin = 1, seed = 48291,
                          control = list(adapt_delta = .98))
        } else {
            control_bayes(chains = 4, cores = cores, warmup = 500, thin = 4, seed = 37182)
        }
        fit <- fit_mcmc(
            "binary", designmat = X, outcome = dat$y, group = dat$group,
            subjid = dat$id, visit = dat$visit, quiet = TRUE,
            method = method_bayes(same_cov = same, n_samples = n, prior_beta_sd = beta_sd,
                                  control = control),
            binary_sampler = if (engine == "PM") sample_binary_pm else NULL
        )
        stopifnot(length(fit$samples$beta) == n, length(fit$samples$sigma) == n)
        groups <- levels(dat$group)
        D <- nlevels(dat$visit)
        tri <- lower.tri(diag(D))
        pairs <- which(tri, arr.ind = TRUE)
        groups_used <- if (same) groups[1] else groups
        corr_names <- unlist(lapply(groups_used, function(g) {
            if (nrow(pairs)) sprintf("%s:rho[%s,%s]", g, pairs[, 1], pairs[, 2]) else character()
        }))
        labels <- c(colnames(X), corr_names)
        if (engine == "PM") {
            a <- vapply(seq_len(n), function(i) {
                sigma <- fit$samples$sigma[[i]]
                stopifnot(identical(names(sigma), groups),
                          all(vapply(sigma, function(R) {
                              all(diag(R) == 1) && isTRUE(isSymmetric(R)) && all(diag(chol(R)) > 0)
                          }, logical(1))))
                if (same) stopifnot(all(vapply(sigma, identical, logical(1), sigma[[1]])))
                c(fit$samples$beta[[i]], unlist(lapply(sigma[groups_used], "[", tri)))
            }, numeric(length(labels)))
            # PM output is interleaved by chain. Rebuild iteration x chain x parameter.
            a <- aperm(array(a, c(length(labels), 4L, n / 4L)), c(3, 2, 1))
        } else {
            pars <- sprintf("beta[%s]", seq_len(ncol(X)))
            if (nrow(pairs)) {
                for (g in seq_along(groups_used)) pars <- c(pars, sprintf("rho[%s,%s]", g, seq_len(nrow(pairs))))
            }
            a <- as.array(fit$fit)[, , pars, drop = FALSE]
        }
        dimnames(a) <- list(NULL, NULL, labels)
        s <- posterior::summarise_draws(posterior::as_draws_array(a), "mean", "sd",
                                        "mcse_mean", "rhat", "ess_bulk", "ess_tail")
        data.frame(model = label, engine, s)
    })
    a <- results[[1]]
    b <- results[[2]]
    stopifnot(identical(a$variable, b$variable))
    b$diff_combined_mcse <- (b$mean - a$mean) / sqrt(a$mcse_mean^2 + b$mcse_mean^2)
    a$diff_combined_mcse <- NA_real_
    message(label, " max difference in combined MCSE: ", signif(max(abs(b$diff_combined_mcse)), 3))
    rbind(a, b)
}

# The fixed grid need not clip tiny orthant probabilities to an epsilon.
tiny <- binary_pm_block(c(-40, -41), c(1, 1), diag(2), matrix(c(.2, .8), 1),
                        matrix(.17, 1))
stopifnot(abs(tiny - sum(pnorm(c(-40, -41), log.p = TRUE))) < 1e-10)
# For a signed pair with zero means, its probability is known analytically.
points <- matrix((seq_len(16384) - .5) / 16384, 1)
for (rho in c(-.9, .9)) {
    R <- matrix(c(1, rho, rho, 1), 2)
    for (sign2 in c(-1, 1)) {
        prob <- binary_pm_block(c(0, 0), c(1, sign2), t(chol(R)), points, matrix(0, 1))
        stopifnot(abs(exp(prob) - (.25 + asin(sign2 * rho) / (2 * pi))) < 1e-7)
    }
}

one <- droplevels(dat[dat$visit == "1", ])
prior_only <- dat
prior_only$y[prior_only$group == "C" & prior_only$visit != "1"] <- NA
comparison <- rbind(
    check_case("one_visit", one, model.matrix(~ group + baseline, one), TRUE, NULL),
    check_case("shared_proper", dat, cbind(X, duplicate_baseline = X[, "baseline"]), TRUE, 1.3),
    check_case("arm_specific_flat", prior_only, X, FALSE, NULL)
)
stopifnot(all(is.finite(comparison$mean)), max(abs(comparison$diff_combined_mcse), na.rm = TRUE) < 5)
write.csv(comparison, "misc/validate_binary_pm_interface_results.csv", row.names = FALSE, na = "")
