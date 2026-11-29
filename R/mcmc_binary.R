# Arrange observed cells in blocks sharing a correlation group and visit pattern.
prepare_stan_data_binary <- function(prepared, method) {
    data <- prepared$data
    ids <- data$ids
    visits <- data$visits
    groups <- levels(data$data[[data$vars$group]])
    D <- length(visits)
    observed <- matrix(prepared$fit_mask, ncol = D, byrow = TRUE)
    keep <- which(rowSums(observed) > 0L)
    assert_that(length(keep) > 0L, msg = "No observed binary outcomes are available for fitting.")

    y <- data$data[[data$vars$outcome]]
    beta_sd <- method$prior_beta_sd
    if (is.null(beta_sd)) {
        assert_that(
            !length(data$vars$covariates),
            msg = "Set a positive `prior_beta_sd` when fitting binary covariates."
        )
        fitted <- data$data[prepared$fit_mask, ]
        cell_counts <- table(
            fitted[[data$vars$group]], fitted[[data$vars$visit]],
            factor(y[prepared$fit_mask], levels = 0:1)
        )
        assert_that(
            all(cell_counts > 0L),
            msg = "Flat binary priors require both outcomes in every arm and visit. Set a positive `prior_beta_sd`."
        )
        beta_sd <- 0
    }

    group <- if (method$same_cov) rep(1L, length(ids)) else
        match(vapply(data$group, as.character, character(1)), groups)
    key <- paste(group, apply(observed, 1L, paste0, collapse = ""))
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
        D = D, P = ncol(prepared$design), G = if (method$same_cov) 1L else length(groups),
        R = length(rows), B = length(blocks), U = length(rows) - length(keep),
        X = unname(prepared$design[rows, , drop = FALSE]),
        sign_y = array(2 * y[rows] - 1, length(rows)),
        K = array(K, length(blocks)),
        visit = do.call(rbind, lapply(patterns, function(vv) c(vv, rep(1L, D - length(vv))))),
        n_subject = array(n_subject, length(blocks)),
        start = array(cumsum(c(1L, utils::head(K * n_subject, -1L))), length(blocks)),
        cov_group = array(vapply(blocks, function(ii) group[ii[1L]], integer(1)), length(blocks)),
        beta_sd = beta_sd, lkj_eta = 1
    )
}

get_stan_model_binary <- function() {
    code <- paste(readLines(find_stan_file("binary_model.stan")), collapse = "\n")
    compile_stan_model(code, "rbmi_binary_model")
}

get_draws_binary <- function(prepared, method, quiet) {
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
    stan_data <- prepare_stan_data_binary(prepared, method)
    variables <- c("beta", if (stan_data$D > 1) "rho")
    fit <- do.call(rstan::sampling, c(list(
        object = get_stan_model_binary(), data = stan_data, pars = variables
    ), control))
    assert_that(fit@mode == 0L, msg = "Stan did not return binary posterior draws.")
    check_mcmc(fit, method$n_samples)
    pars <- rstan::extract(fit, pars = variables)
    data <- prepared$data
    groups <- levels(data$data[[data$vars$group]])
    identity <- diag(stan_data$D)
    lower <- lower.tri(identity)
    samples <- lapply(seq_len(method$n_samples), function(i) {
        sigma <- lapply(seq_along(groups), function(g) {
            covariance <- identity
            if (stan_data$D > 1) {
                covariance[lower] <- pars$rho[i, if (method$same_cov) 1L else g, ]
                covariance <- covariance + t(covariance) - identity
            }
            covariance
        })
        sample_single(
            beta = as.numeric(pars$beta[i, ]),
            sigma = setNames(sigma, groups), ids = data$ids, failed = FALSE
        )
    })
    result <- as_draws(
        method = method, samples = sample_list(samples), data = data, formula = data$formula,
        fit = fit, initialisation = attr(control, "initialisation"), n_failures = 0
    )
    result$binary_design <- prepared[c("terms", "contrasts", "xlevels", "fit_mask")]
    result$binary_design$columns <- colnames(prepared$design)
    result$diagnostics <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
    class(result) <- c("draws_binary", class(result))
    validate(result)
    result
}
