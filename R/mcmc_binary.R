#' Prepare input data to run the Stan model for binary outcomes
#'
#' @description
#' Group observed responses into likelihood blocks by covariance group and
#' observed visit pattern. Within each block, responses, design rows, and
#' auxiliary variables are stored visit by visit.
#'
#' @param ddat Scheduled fixed-effect design matrix.
#' @param subjid Subject identifiers aligned with the design rows.
#' @param visit Factor whose levels give scheduled visit order.
#' @param outcome Binary response vector with NA for cells excluded from fitting.
#' @param group Treatment group factor aligned with the design rows.
#' @param method Bayesian method specification from [method_bayes()].
#'
#' @return A `stan_data_binary` object. A named list containing the inputs
#' required by the `data{}` block of the binary Stan program.
#'
#' - `D`: The number of scheduled visits
#' - `P`: The number of design matrix columns
#' - `G`: The number of covariance groups
#' - `R`: The number of observed responses
#' - `B`: The number of likelihood blocks
#' - `U`: The number of auxiliary variables
#' - `Q`: The observed design matrix in sampling coordinates
#' - `R_inv`: The matrix mapping sampled coefficients to regression coefficients
#' - `sign_y`: The observed responses coded as -1 or 1
#' - `K`: The number of observed visits per block
#' - `visit`: The observed visit indices per block, padded with 1
#' - `n_subject`: The number of subjects per block
#' - `start`: The first response index per block
#' - `v_start`: The first auxiliary variable index per block
#' - `cov_group`: The covariance group index per block
#' - `leading`: The indicator that a block covers the first `K` scheduled visits
#' - `beta_sd`: The coefficient prior standard deviation, with zero for a flat prior
#' - `lkj_eta`: The shape parameter for the LKJ correlation prior
#' - `min_eigen`: The lower bound on the smallest correlation matrix eigenvalue
#' - `grainsize`: The number of blocks per partial sum, initially set to `B`
#'
#' The `"beta_to_theta"` attribute stores the matrix mapping regression
#' coefficients to sampled coefficients. See [binary_design_transform()].
#'
#' @keywords internal
prepare_stan_data_binary <- function(
    ddat,
    subjid,
    visit,
    outcome,
    group,
    method
) {
    groups <- levels(group)
    D <- nlevels(visit)
    assert_that(
        length(groups) >= 2L,
        D > 0L,
        all(is.na(outcome) | outcome %in% 0:1)
    )
    assert_that(
        length(outcome) == nrow(ddat),
        length(group) == length(outcome),
        length(subjid) == length(outcome),
        length(visit) == length(outcome),
        !anyNA(subjid),
        !anyNA(visit),
        !anyNA(group),
        all(table(subjid, visit) == 1L),
        msg = "Expected one row per subject and visit."
    )
    row_order <- order(subjid, visit)
    design <- as.matrix(ddat)[row_order, , drop = FALSE]
    assert_that(
        all(is.finite(design)),
        msg = "Binary model predictors must be finite."
    )
    y <- outcome[row_order]
    group <- group[row_order]
    visit <- visit[row_order]
    observed <- matrix(!is.na(y), ncol = D, byrow = TRUE)
    keep <- which(rowSums(observed) > 0L)
    assert_that(
        length(keep) > 0L,
        msg = "No observed binary outcomes are available for fitting."
    )

    beta_sd <- method$prior_beta_sd
    if (is.null(beta_sd)) {
        fitted <- !is.na(y)
        check_binary_flat_prior(design[fitted, , drop = FALSE], y[fitted])
        beta_sd <- 0
    }

    subject_group <- as.integer(group[!duplicated(subjid[row_order])])
    if (method$same_cov) {
        subject_group[] <- 1L
    } else if (D > 1L) {
        paired <- unique(subject_group[rowSums(observed) > 1L])
        unpaired <- setdiff(seq_along(groups), paired)
        if (length(unpaired)) {
            warning(
                "No subject in group ",
                paste0("`", groups[unpaired], "`", collapse = ", "),
                " has two or more fitted responses, so its latent correlations come from the LKJ prior alone.",
                call. = FALSE
            )
        }
    }
    key <- paste(subject_group, apply(observed, 1L, paste0, collapse = ""))
    blocks <- split(keep, key[keep])
    threads <- rstan::rstan_options("threads_per_chain")
    if (threads > 1L) {
        # reduce_sum slices by block, so cap the block size to balance the threads.
        cap <- ceiling(length(keep) / (8 * threads))
        blocks <- unlist(
            lapply(blocks, function(ii) {
                unname(split(ii, ceiling(seq_along(ii) / cap)))
            }),
            recursive = FALSE
        )
    }
    patterns <- lapply(blocks, function(ii) which(observed[ii[1L], ]))
    K <- lengths(patterns)
    n_subject <- lengths(blocks)
    B <- length(blocks)
    rows <- unlist(
        Map(
            function(ii, vv) {
                rep((ii - 1L) * D, times = length(vv)) +
                    rep(vv, each = length(ii))
            },
            blocks,
            patterns
        ),
        use.names = FALSE
    )
    transform <- binary_design_transform(design[rows, , drop = FALSE])

    # Preserve one-dimensional arrays when only one pattern or cell is present.
    stan_data <- list(
        D = D,
        P = ncol(design),
        G = if (method$same_cov) 1L else length(groups),
        R = length(rows),
        B = B,
        U = length(rows) - length(keep),
        Q = unname(transform$Q),
        R_inv = unname(transform$R_inv),
        sign_y = array(2 * y[rows] - 1, length(rows)),
        K = array(K, B),
        visit = do.call(
            rbind,
            lapply(patterns, function(vv) c(vv, rep(1L, D - length(vv))))
        ),
        n_subject = array(n_subject, B),
        start = array(cumsum(c(1L, utils::head(K * n_subject, -1L))), B),
        v_start = array(
            cumsum(c(1L, utils::head((K - 1L) * n_subject, -1L))),
            B
        ),
        cov_group = array(
            vapply(blocks, function(ii) subject_group[ii[1L]], integer(1)),
            B
        ),
        leading = array(
            as.integer(vapply(
                patterns,
                function(vv) identical(vv, seq_along(vv)),
                logical(1)
            )),
            B
        ),
        beta_sd = beta_sd,
        lkj_eta = if (is.null(method$lkj_eta)) 1 else method$lkj_eta,
        min_eigen = if (is.null(method$min_eigen)) 0 else method$min_eigen,
        grainsize = B
    )
    attr(stan_data, "beta_to_theta") <- unname(transform$R)
    class(stan_data) <- c("list", "stan_data", "stan_data_binary")
    validate(stan_data)
    stan_data
}

#' Validate a `stan_data_binary` object
#'
#' @param x A `stan_data_binary` object.
#' @param ... Not used.
#' @return Invisibly returns `TRUE` if validation succeeds.
#' @export
validate.stan_data_binary <- function(x, ...) {
    msg <- "Invalid Stan Data Object for Binary Outcome"
    is_integer_in <- function(value, lower, upper = Inf) {
        is.numeric(value) && all(is.finite(value)) &&
            all(value == trunc(value) & value >= lower & value <= upper)
    }
    is_finite_numeric <- function(value) {
        is.numeric(value) && all(is.finite(value))
    }

    dimensions <- x[c("D", "P", "G", "R", "B", "U", "grainsize")]
    assert_that(
        all(lengths(dimensions) == 1L),
        all(vapply(dimensions, is_integer_in, logical(1), lower = 0)),
        all(unlist(dimensions[names(dimensions) != "U"]) >= 1),
        msg = msg
    )

    blocks <- x[c("K", "n_subject", "start", "v_start", "cov_group", "leading")]
    beta_to_theta <- attr(x, "beta_to_theta", exact = TRUE)
    block_dims <- lapply(blocks, dim)
    assert_that(
        all(vapply(block_dims, identical, logical(1), as.integer(x$B))),
        identical(dim(x$sign_y), as.integer(x$R)),
        identical(dim(x$visit), as.integer(c(x$B, x$D))),
        identical(dim(x$Q), as.integer(c(x$R, x$P))),
        identical(dim(x$R_inv), rep(as.integer(x$P), 2L)),
        identical(dim(beta_to_theta), dim(x$R_inv)),
        is_finite_numeric(x$Q),
        is_finite_numeric(x$R_inv),
        is_finite_numeric(beta_to_theta),
        is.numeric(x$sign_y),
        all(x$sign_y %in% c(-1, 1)),
        is_integer_in(x$K, 1, x$D),
        is_integer_in(x$visit, 1, x$D),
        is_integer_in(x$n_subject, 1, x$R),
        is_integer_in(x$start, 1, x$R),
        is_integer_in(x$v_start, 1, x$U + 1),
        is_integer_in(x$cov_group, 1, x$G),
        is_integer_in(x$leading, 0, 1),
        msg = msg
    )

    block_rows <- as.numeric(x$K) * x$n_subject
    block_aux <- (as.numeric(x$K) - 1) * x$n_subject
    assert_that(
        sum(block_rows) == x$R,
        sum(block_aux) == x$U,
        all(x$start == cumsum(c(1, utils::head(block_rows, -1L)))),
        all(x$v_start == cumsum(c(1, utils::head(block_aux, -1L)))),
        length(x$beta_sd) == 1L,
        is_finite_numeric(x$beta_sd),
        x$beta_sd >= 0,
        length(x$lkj_eta) == 1L,
        is_finite_numeric(x$lkj_eta),
        x$lkj_eta > 0,
        length(x$min_eigen) == 1L,
        is_finite_numeric(x$min_eigen),
        x$min_eigen >= 0,
        x$min_eigen < 1,
        msg = msg
    )

    for (block in seq_len(x$B)) {
        visits <- x$visit[block, seq_len(x$K[block])]
        assert_that(
            !is.unsorted(visits, strictly = TRUE),
            x$leading[block] == all(visits == seq_along(visits)),
            msg = msg
        )
    }
    invisible(TRUE)
}


#' Condition the binary design for sampling
#'
#' @param design Numeric design matrix of the fitted rows.
#' @return List with `Q`, the design in sampling coordinates, and invertible
#'   matrices `R` and `R_inv` such that `design = Q %*% R`, so the coefficients
#'   are `beta = R_inv %*% theta`. A full-rank design uses the thin QR
#'   decomposition with orthonormal `Q`. Otherwise, which a positive
#'   `prior_beta_sd` allows, non-constant columns are scaled and, given a
#'   nonzero constant column, centred.
#' @keywords internal
binary_design_transform <- function(design) {
    p <- ncol(design)
    decomposition <- qr(design)
    if (decomposition$rank == p) {
        assert_that(identical(decomposition$pivot, seq_len(p)))
        # Orthonormal Q keeps theta on the unit scale of the auxiliary variables,
        # which shortens warmup before the first mass matrix update.
        R <- qr.R(decomposition)
        return(list(
            Q = qr.Q(decomposition),
            R = R,
            R_inv = backsolve(R, diag(p))
        ))
    }
    centre <- colMeans(design)
    spread <- apply(design, 2L, stats::sd)
    constant <- is.na(spread) | spread == 0
    R_inv <- diag(ifelse(constant, 1, 1 / spread), p)
    intercept <- which(constant & centre != 0)[1L]
    if (!is.na(intercept)) {
        R_inv[intercept, !constant] <- -centre[!constant] /
            (centre[intercept] * spread[!constant])
    }
    list(Q = design %*% R_inv, R = solve(R_inv), R_inv = R_inv)
}

#' Check identifiability under a flat binary regression prior
#'
#' @param design Numeric design matrix for observed binary responses.
#' @param outcome Binary responses in design row order.
#' @return TRUE for a full-rank design without separation. Otherwise raises an error.
#' @keywords internal
check_binary_flat_prior <- function(design, outcome) {
    scaled <- scale_binary_design(design)
    assert_that(
        qr(scaled)$rank == ncol(design),
        msg = "Flat binary priors require a full-rank fitted design. Set a positive `prior_beta_sd`."
    )

    assert_that(
        !binary_design_separated(scaled, outcome),
        msg = paste(
            "Flat binary priors are improper under complete or quasi-complete separation.",
            "Set a positive `prior_beta_sd`."
        )
    )
}

#' Rescale predictors before checking rank or separation
#'
#' @param design Numeric design matrix for observed binary responses.
#' @return Matrix with each nonzero column divided by its maximum absolute entry
#'   (bounded below by the smallest positive normalized double).
#' @keywords internal
scale_binary_design <- function(design) {
    scale <- apply(abs(design), 2L, max)
    sweep(design, 2L, pmax(scale, .Machine$double.xmin), "/")
}

#' Detect complete or quasi-complete separation by linear programming
#'
#' @param design Numeric design matrix for observed binary responses.
#' @param outcome Binary responses in design row order.
#' @return Logical scalar indicating whether a coefficient direction gives all
#'   observations nonnegative signed margins and at least one positive margin.
#' @keywords internal
binary_design_separated <- function(design, outcome) {
    if (!requireNamespace("lpSolve", quietly = TRUE)) {
        stop(
            "Install the 'lpSolve' package to check binary designs for separation.",
            call. = FALSE
        )
    }
    # Separation requires nonnegative signed margins and at least one positive
    # margin. By rescaling the direction we can require their sum to be >= 1.
    signed <- unique(design * (2 * outcome - 1))
    # The solver uses nonnegative variables, so split each coefficient into two.
    constraints <- cbind(signed, -signed)
    p <- ncol(design)
    # A near-zero negative margin can satisfy the solver's feasibility
    # tolerance. Increasing the required total margin magnifies that violation
    # without changing whether a separating direction exists.
    for (total in c(1, 1e4, 1e8)) {
        fit <- lpSolve::lp(
            direction = "min",
            objective.in = rep(1, ncol(constraints)),
            const.mat = rbind(constraints, colSums(constraints)),
            const.dir = rep(">=", nrow(constraints) + 1L),
            const.rhs = c(rep(0, nrow(constraints)), total)
        )
        if (fit$status == 2L) {
            return(FALSE)
        }
        if (fit$status != 0L) {
            break
        }
        direction <- fit$solution[seq_len(p)] - fit$solution[p + seq_len(p)]
        margins <- drop(signed %*% direction)
        # Margins that are zero at the optimal vertex carry the solver's
        # relative error, which exceeds floating-point roundoff.
        tolerance <- sqrt(.Machine$double.eps) *
            drop(abs(signed) %*% abs(direction))
        if (all(margins >= -tolerance) && any(margins > tolerance)) {
            return(TRUE)
        }
    }
    stop("Could not verify a binary separation direction.", call. = FALSE)
}

#' Compile the Stan model for binary outcomes
#'
#' @return An `rstan::stanmodel` for the longitudinal binary probit likelihood.
#'
#' @keywords internal
get_stan_model_binary <- function() {
    code <- paste(
        readLines(find_stan_file("binary_model.stan")),
        collapse = "\n"
    )
    compile_stan_model(code, "rbmi_binary_model")
}

#' Complete Stan control options for binary outcomes
#'
#' @param method Bayesian method specification from [method_bayes()].
#' @param quiet Logical indicating whether Stan progress output is suppressed.
#' @param stan_data A `stan_data_binary` object from [prepare_stan_data_binary()],
#'   used to map initial `beta` values to the sampled `theta`.
#'
#' @return The completed `control` list, including calculated `iter` and
#'   `refresh` values and binary-compatible initialization. Random initialization
#'   defaults to `init_r = 0.5` and adaptation to `adapt_delta = 0.95`.
#'
#' @keywords internal
complete_control_bayes_binary <- function(method, quiet, stan_data) {
    assert_that(
        identical(method$covariance, "us"),
        msg = 'Binary outcomes require covariance = "us".'
    )
    assert_that(
        is.logical(method$same_cov) &&
            length(method$same_cov) == 1L &&
            !is.na(method$same_cov),
        msg = "`same_cov` must be TRUE or FALSE."
    )
    control <- method$control
    counts <- list(
        control$warmup,
        control$chains,
        control$thin,
        method$n_samples
    )
    assert_that(
        all(lengths(counts) == 1L) &&
            is.numeric(control$warmup) &&
            is.numeric(control$chains) &&
            is.numeric(control$thin) &&
            is.numeric(method$n_samples) &&
            are_valid_counts(unlist(counts)) &&
            all(unlist(counts[-1]) > 0),
        msg = "Specify nonnegative integer warmup and positive integer chains, thin and n_samples."
    )
    control <- complete_control_bayes_common(
        control,
        method$n_samples,
        quiet,
        "binary"
    )
    assert_that(
        control$iter <= .Machine$integer.max,
        msg = "The binary sampler iteration budget exceeds the supported integer range."
    )
    init <- control$init
    valid_init <- is.function(init) ||
        (length(init) == 1L &&
            (identical(init, "random") ||
                identical(init, "0") ||
                (is.numeric(init) && isTRUE(init == 0)))) ||
        (is.list(init) &&
            length(init) == control$chains &&
            all(vapply(
                init,
                function(x) is.list(x) && !is.null(names(x)),
                logical(1)
            )))
    assert_that(
        valid_init,
        msg = 'Binary init must be "auto", "random", 0, a function or a list of named initial values per chain.'
    )
    if (is.null(control$init_r)) {
        control$init_r <- 0.5
    }
    if (is.null(control$control$adapt_delta)) {
        control$control$adapt_delta <- 0.95
    }
    beta_to_theta <- attr(stan_data, "beta_to_theta")
    if (is.function(init)) {
        control$init <- function(chain_id = 1) {
            values <- if ("chain_id" %in% names(formals(init))) {
                init(chain_id = chain_id)
            } else {
                init()
            }
            binary_init_to_theta(values, beta_to_theta)
        }
    } else if (is.list(init)) {
        control$init <- lapply(
            init,
            binary_init_to_theta,
            beta_to_theta = beta_to_theta
        )
    }
    control
}

#' Map binary initial values to the sampled Stan parameters
#'
#' The binary model samples coefficients in QR coordinates `theta`. Initial
#' coefficients given as `beta` are converted to `theta`; other values are
#' passed to Stan unchanged.
#'
#' @param values Named list of initial values for one chain, with names among
#'   `beta`, `theta`, `L_Gamma` and `v`.
#' @param beta_to_theta Matrix mapping regression coefficients to `theta`, as in
#'   attribute `"beta_to_theta"` of [prepare_stan_data_binary()].
#' @return `values` with `beta` replaced by the corresponding `theta`.
#' @keywords internal
binary_init_to_theta <- function(values, beta_to_theta) {
    unknown <- setdiff(names(values), c("beta", "theta", "L_Gamma", "v"))
    assert_that(
        length(unknown) == 0L,
        msg = paste0(
            "Binary initial values must be named among `beta`, `theta`, ",
            "`L_Gamma` and `v`; got ",
            paste0("`", unknown, "`", collapse = ", "),
            "."
        )
    )
    if (!is.null(values$beta)) {
        assert_that(
            is.null(values$theta),
            msg = "Specify binary initial coefficients as `beta` or `theta`, not both."
        )
        values$theta <- as.vector(beta_to_theta %*% values$beta)
        values$beta <- NULL
    }
    values
}

#' Extract draws from a Stan fit object for binary outcomes
#'
#' @param fit An `rstan::stanfit` object produced by the binary model.
#' @param method Bayesian method specifying the sample count and covariance sharing.
#' @param n_visits Number of scheduled visits.
#' @param groups Treatment group labels in fitted factor-level order.
#'
#' @return A named list with `beta` and `sigma` components. Each component is a
#'   list with one element per retained posterior draw. Each `sigma` draw contains
#'   a unit-diagonal correlation matrix for each named treatment group.
#'
#' @keywords internal
extract_draws_binary <- function(fit, method, n_visits, groups) {
    variables <- c("beta", if (n_visits > 1) "rho")
    pars <- rstan::extract(fit, pars = variables)
    identity <- diag(n_visits)
    lower <- lower.tri(identity)
    sigma <- lapply(seq_len(method$n_samples), function(i) {
        reconstruct <- function(g) {
            covariance <- identity
            if (n_visits > 1) {
                covariance[lower] <- pars$rho[i, g, ]
                covariance <- covariance + t(covariance) - identity
            }
            covariance
        }
        correlations <- if (method$same_cov) {
            rep(list(reconstruct(1L)), length(groups))
        } else {
            lapply(seq_along(groups), reconstruct)
        }
        setNames(correlations, groups)
    })
    beta <- lapply(seq_len(method$n_samples), function(i) {
        as.numeric(pars$beta[i, ])
    })
    list(beta = beta, sigma = sigma)
}
