#' Fit a logistic regression at selected scheduled visits
#'
#' This function is supposed to be used with [analyse()] for a binary endpoint
#' with two or more treatment arms.
#'
#' By default, each non-reference group is compared with the first group factor level.
#' Supply named contrasts through `set_vars(group_contrasts = ...)` to override
#' these comparisons, as in [ancova()].
#'
#' Two methods are available for fitting the logistic regression:
#' maximum likelihood and mean bias reduction (also known as Firth logistic regression).
#' Maximum likelihood requires both outcomes in every arm. More specifically,
#' the data is checked for linear separation if covariates are included before fitting
#' the logistic regression model. The package `lpSolve` is required for this check.
#' Mean bias reduction (Firth logistic regression) uses instead the `brglm2` package and
#' can estimate the contrast also under linear separation.
#'
#' Both methods adjust for covariates specified via `vars$covariates` within each visit,
#' excluding rows with missing model variables. As in ANCOVA, visit terms and
#' treatment-group interactions are not supported.
#'
#' With adjustment covariates, the log odds ratio is conditional on them.
#' Odds ratios are non-collapsible, so even in a randomised trial the
#' conditional odds ratio generally differs from the marginal odds ratio,
#' which compares response probabilities averaged over the population.
#' Without covariates the estimate is the marginal odds ratio. In order to obtain a marginal
#' risk difference, risk ratio or odds ratio, pass your own analysis function
#' to [analyse()], for example using the `beeca` or `RobinCar2` packages.
#'
#' @param data A completed longitudinal dataset.
#' @param vars A visit-based specification created with [set_vars()].
#' @param visits Character vector of visit labels, in the desired output order.
#'   The default (`NULL`) fits a separate model at every observed visit in
#'   factor level order.
#' @param method Either `"ml"` for maximum likelihood or `"firth"` for
#'   mean bias reduction.
#'
#' @return A list with the visit appended to each contrast name, for example
#'   `log_odds_ratio_Week 8` and `log_odds_ratio_alt2_Week 8` for the
#'   second and third groups compared versus the first. Each list element contains
#'   `est`, `se`, and `df = Inf` for large-sample complete-data inference. When used
#'   with [analyse()], [pool()] also reports the odds ratio and its interval
#'   by exponentiating the pooled log odds ratio and confidence limits.
#'
#' @examplesIf requireNamespace("brglm2", quietly = TRUE)
#' set.seed(195)
#' sigma <- 0.5^abs(outer(0:3, 0:3, "-"))
#' pars_c <- set_simul_pars(
#'     mu = qnorm(c(0.3, 0.4, 0.45, 0.5)),
#'     sigma = sigma,
#'     n = 100
#' )
#' pars_t <- pars_c
#' pars_t$mu <- qnorm(c(0.3, 0.5, 0.6, 0.7))
#' data <- simulate_binary_data(pars_c, pars_t, post_ice1_traj = "MAR")
#' # Outcomes without intercurrent events are complete, as after imputation.
#' vars <- set_vars(
#'     subjid = "id",
#'     visit = "visit",
#'     group = "group",
#'     outcome = "outcome_noICE",
#'     covariates = "outcome_bl"
#' )
#' binary_logistic(data, vars, visits = "3", method = "firth")
#' @export
binary_logistic <- function(
    data,
    vars,
    visits = NULL,
    method = c("ml", "firth")
) {
    method <- match.arg(method)
    validate(vars)
    assert_that(
        uses_visit(vars),
        msg = "Binary logistic analysis requires visit-based data."
    )
    assert_that(
        all(c(vars$visit, vars$group, vars$outcome) %in% names(data)),
        msg = "The visit, group and outcome columns must be present in `data`."
    )
    formula <- as_simple_formula(vars$outcome, c(vars$group, vars$covariates))
    assert_that(
        all(all.vars(formula) %in% names(data)),
        msg = "Analysis variables must be present in data."
    )
    assert_that(
        !vars$visit %in% all.vars(formula),
        msg = "Visit cannot be a covariate in a visit-specific analysis."
    )
    assert_that(
        !formula_has_interaction(formula, vars$group),
        msg = "Interactions involving the treatment group are not supported."
    )
    visit_column <- data[[vars$visit]]
    observed_visits <- as.character(unique(visit_column))
    if (is.null(visits)) {
        visits <- observed_visits[order(match(
            observed_visits,
            levels(visit_column)
        ))]
    }
    assert_that(
        is.character(visits) &&
            length(visits) > 0L &&
            !anyNA(visits) &&
            !anyDuplicated(visits) &&
            all(visits %in% observed_visits),
        msg = "Specify distinct visits present in the data."
    )
    group <- data[[vars$group]]
    assert_that(
        is.factor(group) && nlevels(group) >= 2L,
        msg = "Binary logistic analysis requires a group factor with at least two levels."
    )
    contrasts <- ancova_resolve_contrasts(
        vars$group_contrasts,
        levels(group),
        ancova_group_labels(nlevels(group))
    )
    fits <- lapply(unname(visits), function(visit) {
        binary_logistic_single(data, vars, visit, method, contrasts, formula)
    })
    result <- unlist(fits, recursive = FALSE)
    assert_that(
        !anyDuplicated(names(result)),
        msg = "Contrast and visit names must produce unique parameter names."
    )
    attr(result, "rbmi_par_meta") <- do.call(
        rbind,
        lapply(fits, attr, "rbmi_par_meta")
    )
    result
}

#' Estimate treatment contrasts at one visit
#'
#' Estimate treatment contrasts at a single scheduled visit using logistic regression.
#'
#' @param data Completed longitudinal data frame.
#' @param vars Variable specification from [set_vars()].
#' @param visit Label of the scheduled visit to analyse.
#' @param method Logistic fitting method, either `"ml"` or `"firth"`.
#' @param contrasts Named contrast specifications from [ancova_resolve_contrasts()].
#' @param formula Logistic model formula including the outcome and treatment group.
#'
#' @return Named list of log odds contrasts with estimates, standard errors and degrees
#'   of freedom. The `rbmi_par_meta` attribute identifies their groups and visit.
#' @keywords internal
binary_logistic_single <- function(
    data,
    vars,
    visit,
    method,
    contrasts,
    formula
) {
    group <- data[[vars$group]]
    y <- data[[vars$outcome]]
    keep <- which(data[[vars$visit]] == visit & !is.na(y))
    assert_that(
        is.numeric(y) && all(y[keep] %in% 0:1) && !anyNA(group[keep]),
        msg = "Endpoint observations require numeric binary outcomes and known treatment groups."
    )
    endpoint <- data[keep, all.vars(formula), drop = FALSE]
    frame <- stats::model.frame(formula, endpoint, na.action = stats::na.omit)
    cells <- table(
        frame[[vars$group]],
        factor(stats::model.response(frame), levels = 0:1)
    )
    assert_that(
        all(rowSums(cells) > 0L),
        msg = "All treatment arms must be represented at the endpoint visit."
    )
    if (method == "ml") {
        assert_that(
            all(cells > 0L),
            msg = "The maximum-likelihood contrast is not estimable. Consider method = 'firth'."
        )
        if (length(vars$covariates)) {
            design <- stats::model.matrix(formula, frame)
            assert_that(
                !binary_design_separated(
                    scale_binary_design(design),
                    stats::model.response(frame)
                ),
                msg = "The maximum-likelihood contrast is not estimable under separation. Consider method = 'firth'."
            )
        }
        fit <- stats::glm(
            formula,
            data = endpoint,
            na.action = stats::na.omit,
            family = stats::binomial()
        )
    } else {
        if (!requireNamespace("brglm2", quietly = TRUE)) {
            stop(
                "Install the 'brglm2' package to use method = 'firth'.",
                call. = FALSE
            )
        }
        fit <- stats::glm(
            formula,
            data = endpoint,
            na.action = stats::na.omit,
            family = stats::binomial(),
            method = brglm2::brglmFit,
            control = list(type = "AS_mean")
        )
    }
    assert_that(
        isTRUE(fit$converged),
        msg = "The binary logistic regression did not converge."
    )
    assert_that(
        fit$rank == length(stats::coef(fit)),
        msg = "The binary analysis design is rank-deficient at the selected visit."
    )
    # With no treatment interactions, the contrast is the same at every
    # covariate profile. Use one observed profile included in the fit.
    levels_group <- fit$xlevels[[vars$group]]
    first_row <- rownames(fit$model)[1L]
    reference_data <- endpoint[
        rep(first_row, length(levels_group)),
        ,
        drop = FALSE
    ]
    reference_data[[vars$group]][] <- levels_group
    contrast_design <- stats::model.matrix(
        stats::delete.response(stats::terms(fit)),
        reference_data,
        contrasts.arg = fit$contrasts,
        xlev = fit$xlevels
    )
    beta <- stats::coef(fit)
    covariance <- stats::vcov(fit)
    result <- lapply(contrasts, function(contrast) {
        ancova_linear_contrast(
            contrast$weights,
            beta,
            covariance,
            Inf,
            contrast_design
        )
    })
    parameters <- vapply(contrasts, `[[`, character(1), "parameter")
    parameters <- if (is.null(vars$group_contrasts)) {
        sub("^trt", "log_odds_ratio", parameters)
    } else {
        parameters
    }
    names(result) <- paste0(parameters, "_", visit)
    attr(result, "rbmi_par_meta") <- data.frame(
        parameter = names(result),
        estimate_type = "contrast",
        group = vars$group,
        group_level_1 = vapply(contrasts, `[[`, character(1), "level_1"),
        group_level_2 = vapply(contrasts, `[[`, character(1), "level_2"),
        contrast_label = vapply(contrasts, `[[`, character(1), "label"),
        visit = visit,
        stringsAsFactors = FALSE
    )
    result
}

attr(binary_logistic, "transform") <- list(
    transform = exp,
    derivative = exp,
    scale = "odds ratio"
)
