# Arrange observed cells in blocks sharing a correlation group and visit pattern.
prepare_stan_data_binary <- function(ddat, subjid, visit, outcome, group, method) {
    groups <- levels(group)
    D <- nlevels(visit)
    assert_that(length(groups) == 2L, D > 0L, all(is.na(outcome) | outcome %in% 0:1))
    assert_that(
        length(outcome) == nrow(ddat), length(group) == length(outcome),
        length(subjid) == length(outcome), length(visit) == length(outcome),
        !anyNA(subjid), !anyNA(visit), !anyNA(group),
        all(table(subjid, visit) == 1L),
        msg = "Expected one row per subject and visit."
    )
    row_order <- order(subjid, visit)
    design <- as.matrix(ddat)[row_order, , drop = FALSE]
    assert_that(all(is.finite(design)), msg = "Binary model predictors must be finite.")
    y <- outcome[row_order]
    group <- group[row_order]
    visit <- visit[row_order]
    observed <- matrix(!is.na(y), ncol = D, byrow = TRUE)
    keep <- which(rowSums(observed) > 0L)
    assert_that(length(keep) > 0L, msg = "No observed binary outcomes are available for fitting.")

    beta_sd <- method$prior_beta_sd
    if (is.null(beta_sd)) {
        # A flat prior is supported for a separate coefficient per arm and visit.
        cell <- interaction(group, visit, drop = FALSE)
        cell_rows <- match(levels(cell), as.character(cell))
        cell_design <- design[cell_rows, , drop = FALSE]
        assert_that(
            ncol(design) == nlevels(cell) && !anyNA(cell_rows) &&
                all(design == cell_design[as.integer(cell), , drop = FALSE]) &&
                qr(cell_design)$rank == nlevels(cell),
            msg = "Set a positive `prior_beta_sd` when fitting binary covariates."
        )
        cell_counts <- table(group, visit, factor(y, levels = 0:1))
        assert_that(
            all(cell_counts > 0L),
            msg = "Flat binary priors require both outcomes in every arm and visit. Set a positive `prior_beta_sd`."
        )
        beta_sd <- 0
    }

    subject_group <- as.integer(group[!duplicated(subjid[row_order])])
    if (method$same_cov) subject_group[] <- 1L
    key <- paste(subject_group, apply(observed, 1L, paste0, collapse = ""))
    blocks <- split(keep, key[keep])
    # Reverse the integration order within each pattern as in the prototype.
    patterns <- lapply(blocks, function(ii) rev(which(observed[ii[1L], ])))
    K <- lengths(patterns)
    n_subject <- lengths(blocks)
    rows <- unlist(Map(function(ii, vv) {
        rep((ii - 1L) * D, each = length(vv)) + rep(vv, times = length(ii))
    }, blocks, patterns), use.names = FALSE)

    # Preserve one-dimensional arrays when only one pattern or cell is present.
    list(
        D = D, P = ncol(design), G = if (method$same_cov) 1L else length(groups),
        R = length(rows), B = length(blocks), U = length(rows) - length(keep),
        X = unname(design[rows, , drop = FALSE]),
        sign_y = array(2 * y[rows] - 1, length(rows)),
        K = array(K, length(blocks)),
        visit = do.call(rbind, lapply(patterns, function(vv) c(vv, rep(1L, D - length(vv))))),
        n_subject = array(n_subject, length(blocks)),
        start = array(cumsum(c(1L, utils::head(K * n_subject, -1L))), length(blocks)),
        cov_group = array(vapply(blocks, function(ii) subject_group[ii[1L]], integer(1)), length(blocks)),
        beta_sd = beta_sd, lkj_eta = 1
    )
}

get_stan_model_binary <- function() {
    code <- paste(readLines(find_stan_file("binary_model.stan")), collapse = "\n")
    compile_stan_model(code, "rbmi_binary_model")
}

complete_control_bayes_binary <- function(method, quiet) {
    assert_that(
        identical(method$covariance, "us"),
        msg = 'Binary outcomes require covariance = "us".'
    )
    assert_that(
        is.logical(method$same_cov) && length(method$same_cov) == 1L && !is.na(method$same_cov),
        msg = "`same_cov` must be TRUE or FALSE."
    )
    control <- method$control
    counts <- list(control$warmup, control$chains, control$thin, method$n_samples)
    valid_count <- function(x) is.numeric(x) && length(x) == 1L &&
        is.finite(x) && x >= 0 && x == floor(x)
    assert_that(
        all(vapply(counts, valid_count, logical(1))) && all(unlist(counts[-1]) > 0),
        msg = "Specify nonnegative integer warmup and positive integer chains, thin and n_samples."
    )
    control <- complete_control_bayes_common(control, method$n_samples, quiet, "binary")
    assert_that(
        control$iter <= .Machine$integer.max,
        msg = "The binary sampler iteration budget exceeds the supported integer range."
    )
    init <- control$init
    valid_init <- is.function(init) ||
        (length(init) == 1L && (identical(init, "random") || identical(init, "0") ||
            (is.numeric(init) && isTRUE(init == 0)))) ||
        (is.list(init) && length(init) == control$chains &&
            all(vapply(init, function(x) is.list(x) && !is.null(names(x)), logical(1))))
    assert_that(
        valid_init,
        msg = 'Binary init must be "auto", "random", 0, a function or a list of named initial values per chain.'
    )
    control
}

extract_draws_binary <- function(fit, method, n_visits, groups) {
    variables <- c("beta", if (n_visits > 1) "rho")
    pars <- rstan::extract(fit, pars = variables)
    identity <- diag(n_visits)
    lower <- lower.tri(identity)
    sigma <- lapply(seq_len(method$n_samples), function(i) {
        correlations <- lapply(seq_along(groups), function(g) {
            covariance <- identity
            if (n_visits > 1) {
                covariance[lower] <- pars$rho[i, if (method$same_cov) 1L else g, ]
                covariance <- covariance + t(covariance) - identity
            }
            covariance
        })
        setNames(correlations, groups)
    })
    beta <- lapply(seq_len(method$n_samples), function(i) as.numeric(pars$beta[i, ]))
    list(beta = beta, sigma = sigma)
}
