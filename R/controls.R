#' Control the computational details of the imputation methods
#'
#' @description
#'
#' These functions control lower level computational details of the imputation methods.
#'
#' @name control
#'
#' @param warmup a numeric, the number of warmup iterations for the MCMC sampler.
#'
#' @param thin a numeric, the thinning rate of the MCMC sampler.
#'
#' @param chains a numeric, the number of chains to run in parallel.
#'
#' @param init Initialisation policy or Stan initial values; see the details.
#'
#' @param seed a numeric, the seed used to initialise the MCMC sampler.
#'
#' @param ... additional arguments to be passed to [rstan::sampling()].
#'
#' @param two_step Logical. Set to `TRUE` to adapt each chain during warmup,
#' then restart it from its first post-warmup draw. All chains restart with
#' the unit metric, adaptation disabled and a common fixed step size equal to
#' the smallest adapted chain step size capped at 0.005. Only the second
#' stage contributes posterior draws. This option requires positive warmup
#' and can increase runtime. Check the diagnostics of the returned fit.
#'
#' @details
#'
#' Currently only the Bayesian imputation via [method_bayes()] uses a control function:
#'
#' - The default `init = "auto"` uses MMRM estimates for continuous outcomes with one chain,
#' and random initialisation otherwise. (With more than one chain, `"mmrm"` starts
#' all chains at the same values, which makes convergence diagnostics such as R-hat
#' less reliable, so a warning is given.) Explicit `"mmrm"` initialisation
#' is only supported for continuous outcomes. Other `init` values are passed
#' unchanged to [rstan::sampling()]: `"random"`,
#' `0` or `"0"` (zero on Stan's unconstrained scale), a list of named lists
#' (one per chain), or a function returning a named list, optionally accepting
#' `chain_id`. Omitted parameters use Stan's random initialisation.
#' Custom lists and functions must use the internal Stan parameterisation and
#' constrained parameter scales. For counts, `beta` follows the internally scaled
#' design matrix column order, and `phi` has one value per dispersion group
#' (one when `same_cov = TRUE`), strictly greater than `.Machine$double.eps`.
#' For continuous outcomes, initial values use `theta` and covariance-specific
#' parameters. Note that these are not coefficients on the original data scale.
#' - The `seed` argument is used to set the seed for the MCMC sampler. By default, a random seed
#' is generated from R's random number generator, such that outside invocation of the `set.seed()`
#' call can effectively set the seed. Note that this means that calling `control_bayes()` (or
#' `method_bayes()`, which calls `control_bayes()` by default) without an explicit `seed` advances
#' R's random number stream. Due to R's lazy evaluation this may happen at a different point than
#' expected, e.g. `draws(..., method = method_bayes())` only generates the Stan seed once
#' `draws()` has started. See the note below for how to ensure reproducibility.
#' - The samples are split across the chains, such that each chain produces `n_samples / chains`
#' (rounded up) samples. The total number of samples that will be returned across all chains is `n_samples`
#' as specified in [method_bayes()].
#' - Therefore, the additional parameters passed to [rstan::sampling()] must not contain
#' `n_samples` or `iter`. Instead, the number of samples must only be provided directly via the
#' `n_samples` argument of [method_bayes()]. Similarly, the `refresh` argument is also not allowed
#' here, instead use the `quiet` argument directly in [draws()].
#'
#' @note For full reproducibility of the imputation results, it is recommended to both:
#' 1. explicitly set the `seed` argument in `control_bayes()`, and
#' 2. use a `set.seed()` call immediately before calling the `draws()` function.
#'
#' It is not sufficient to merely set the `seed` argument in the `control` list, as other
#' parts of [draws()] and the downstream [impute()] step may also rely on R's random number generator.
#' Conversely, relying on `set.seed()` alone without an explicit `seed` can be surprising: the
#' following calls all produce different results because the default Stan seed is drawn at
#' different points of R's random number stream:
#'
#' ```
#' set.seed(101); method <- method_bayes(); draws(..., method = method)
#' set.seed(101); method <- method_bayes(); set.seed(101); draws(..., method = method)
#' set.seed(101); draws(..., method = method_bayes())
#' ```
#'
#' Setting an explicit `seed` in `control_bayes()` avoids this ambiguity.
#'
#' @return
#' A named list of control parameters (`warmup`, `thin`, `chains`, `init`,
#' `seed`, `two_step` and any additional arguments passed via `...`) that control the MCMC
#' sampler used by [method_bayes()].
#'
#' @examples
#' # Default control settings
#' control_bayes()
#'
#' # Customise the warmup, thinning and seed used by the MCMC sampler
#' control_bayes(warmup = 200, thin = 5, seed = 1821)
#'
#' # Pass the control settings on to method_bayes()
#' method_bayes(
#'     n_samples = 150,
#'     control = control_bayes(warmup = 200, thin = 5, seed = 1821)
#' )
#'
#' @export
control_bayes <- function(
    warmup = 200,
    thin = 50,
    chains = 1,
    init = "auto",
    seed = sample.int(.Machine$integer.max, 1),
    ...,
    two_step = FALSE
) {
    assert_that(assertthat::is.flag(two_step), !is.na(two_step))
    additional_pars <- names(list(...))

    if (any(c("n_samples", "iter") %in% additional_pars)) {
        stop(
            "Instead of providing `n_samples` or `iter` here, please specify the",
            " number of samples directly via the `n_samples`",
            " argument of `method_bayes()`"
        )
    }
    if ("refresh" %in% additional_pars) {
        stop(
            "Instead of the `refresh` argument here, please provide the `quiet` argument",
            " directly to `draws()`"
        )
    }
    if (identical(init, "mmrm") && chains > 1) {
        warning(
            "`init = \"mmrm\"` starts all ",
            chains,
            " chains at the same values, ",
            "which makes convergence diagnostics such as R-hat less reliable. ",
            "Consider `init = \"random\"`.",
            call. = FALSE
        )
    }
    list(
        warmup = warmup,
        thin = thin,
        chains = chains,
        init = init,
        seed = seed,
        two_step = two_step,
        ...
    )
}

#' Preparation of Initial Values for MCMC Sampler
#'
#' This function is used by [complete_control_bayes()] when the `init` argument is set to `"mmrm"`.
#' It converts the MMRM estimates to the names and shapes of the parameters of the Stan model:
#' `theta`, plus `Sigma` (`"us"`), `corr_chol` and `vars` (`"us"` with LKJ prior), `var_const`
#' (homogeneous variance structures) or `vars` (heterogeneous variance structures), and `rho` or
#' `rhos` (correlation parameters).
#'
#' @param stan_data A list containing the Stan data, including the number of covariance groups `G`.
#' @param mmrm_initial A list containing the initial values from the MMRM, including attribute `cov_param_names`
#'   specifying the names of the covariance parameters.
#' @param chains The number of chains.
#' @param covariance A character string indicating the type of covariance structure.
#' @param prior_cov A character string indicating the type of prior for the covariance parameters.
#' @return A list of initial values for the MCMC sampler, one per chain.
#'
#' @keywords internal
prepare_init_vals <- function(
    stan_data,
    mmrm_initial,
    chains,
    covariance,
    prior_cov
) {
    assert_that(is.list(stan_data))
    assert_that(assertthat::is.count(stan_data$G))
    assert_that(is.list(mmrm_initial))
    assert_that(assertthat::is.count(chains))
    assert_that(assertthat::is.string(covariance))
    assert_that(assertthat::is.string(prior_cov))

    # fit_mmrm() repeats shared estimates per group, while Stan then has G = 1.
    params <- lapply(
        mmrm_initial[attr(mmrm_initial, "cov_param_names")],
        `[`,
        seq_len(stan_data$G)
    )

    init_vals <- list(
        theta = as.vector(stan_data$R %*% mmrm_initial$beta)
    )
    if (covariance == "us" && prior_cov == "lkj") {
        init_vals$vars <- stack_by_group(lapply(params[["sigma"]], diag))
        init_vals$corr_chol <- stack_by_group(lapply(
            params[["sigma"]],
            function(sigma) t(chol(stats::cov2cor(sigma)))
        ))
    } else if (covariance == "us") {
        init_vals$Sigma <- stack_by_group(params[["sigma"]])
    } else {
        if (covariance %in% c("ar1", "cs", "ad", "toep")) {
            init_vals$var_const <- array(
                unlist(params[["sd"]])^2,
                dim = stan_data$G
            )
        } else {
            init_vals$vars <- stack_by_group(params[["sds"]])^2
        }
        if (covariance %in% c("ar1", "ar1h", "cs", "csh")) {
            init_vals$rho <- array(unlist(params[["rho"]]), dim = stan_data$G)
        } else {
            init_vals$rhos <- stack_by_group(params[["rhos"]])
        }
    }
    replicate(
        chains,
        init_vals,
        simplify = FALSE
    )
}

#' Stack Per-Group Values into a Stan Array
#'
#' @param x A list with one numeric vector or one matrix per group.
#' @return A matrix (vectors) or 3-dimensional array (matrices) with the groups
#'   along the first dimension, as expected by `rstan` for Stan variables declared
#'   as `array[G] vector` or `array[G] matrix`.
#'
#' @keywords internal
stack_by_group <- function(x) {
    assert_that(is.list(x), length(x) > 0)
    assert_that(all(vapply(x, is.numeric, logical(1))))
    if (is.matrix(x[[1]])) {
        stacked <- array(unlist(x), dim = c(dim(x[[1]]), length(x)))
        return(aperm(stacked, c(3, 1, 2)))
    }
    # rbind() keeps a G x 1 matrix for length-1 vectors, unlike simplification.
    unname(do.call(rbind, x))
}

#' Complete Common Stan Control Options for Bayesian Methods
#'
#' This function completes the control options list for Bayesian methods by setting
#' the number of iterations, refresh rate, and initial values based on the provided arguments.
#'
#' @param control A list containing part of the control options. Must not contain
#'   `iter`, `refresh`, `object`, `data`, or `pars`.
#' @param n_samples Number of samples to be drawn.
#' @param quiet A logical indicating whether to suppress output during sampling.
#'
#' @param outcome Outcome type used to resolve the initialisation policy.
#'
#' @return A completed control options list including computed `iter` and
#'   `refresh` values and resolved `init`. The `initialisation` attribute retains
#'   the resolved policy before model-specific expansion of starting values.
#'
#' @keywords internal
complete_control_bayes_common <- function(
    control,
    n_samples,
    quiet,
    outcome = c("continuous", "count", "binary")
) {
    outcome <- match.arg(outcome)
    assertthat::assert_that(is.list(control))
    control_pars <- names(control)
    if ("iter" %in% control_pars) {
        stop(
            "`method$control$iter` must not be specified directly, please use `method$n_samples`"
        )
    }
    assertthat::assert_that(
        assertthat::is.number(control$warmup),
        assertthat::is.number(control$thin),
        assertthat::is.number(control$chains),
        assertthat::is.number(n_samples)
    )
    n_samples_per_chain <- ceiling(n_samples / control$chains)
    control$iter <- control$warmup + control$thin * n_samples_per_chain
    if ("refresh" %in% control_pars) {
        stop(
            "`method$control$refresh` must not be specified directly, please use `quiet`"
        )
    }
    control$refresh <- ife(
        quiet,
        0,
        ceiling(control$iter / 10)
    )
    if (any(c("object", "data", "pars") %in% control_pars)) {
        stop(
            "The `object`, `data` and `pars` arguments must not be specified",
            " in `method$control`"
        )
    }
    # Resolve policies without evaluating user-supplied initialisers.
    if (identical(control$init, "auto")) {
        control$init <- if (outcome == "continuous" && control$chains == 1) {
            "mmrm"
        } else {
            "random"
        }
    }
    if (identical(control$init, "mmrm") && outcome != "continuous") {
        stop(
            'init = "mmrm" requires continuous outcomes; use "auto" or "random".'
        )
    }
    # Keep the policy before model-specific code expands MMRM starting values.
    attr(control, "initialisation") <- control$init
    control
}

#' Completion of the Control Options List
#'
#' This function completes the control options list for Bayesian methods by setting
#' the number of iterations, refresh rate, and initial values based on the provided arguments.
#'
#' @param control A list containing part of the control options. Must not contain
#'   `iter`, `refresh`, `object`, `data`, or `pars`.
#' @param n_samples Number of samples to be drawn.
#' @param quiet A logical indicating whether to suppress output during sampling.
#' @param stan_data A list containing the Stan data.
#' @param mmrm_initial A list containing the initial values from the MMRM.
#' @param covariance A character string indicating the type of covariance structure.
#' @param prior_cov A character string indicating the type of prior for the covariance parameters.
#' @return A completed control options list with the necessary parameters for Bayesian sampling.
#'
#' @keywords internal
complete_control_bayes <- function(
    control,
    n_samples,
    quiet,
    stan_data,
    mmrm_initial,
    covariance,
    prior_cov
) {
    control <- complete_control_bayes_common(
        control = control,
        n_samples = n_samples,
        quiet = quiet
    )
    control$init <- ife(
        identical(control$init, "mmrm"),
        prepare_init_vals(
            stan_data = stan_data,
            mmrm_initial = mmrm_initial,
            chains = control$chains,
            covariance = covariance,
            prior_cov = prior_cov
        ),
        control$init
    )
    control
}
