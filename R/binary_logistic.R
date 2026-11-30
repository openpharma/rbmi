#' Fit a treatment-only logistic regression at selected scheduled visits
#'
#' Use this callback with [analyse()] for a binary endpoint with two or more treatment arms.
#' By default, each non-reference group is compared with the first group factor level.
#' Supply named contrasts through `set_vars(group_contrasts = ...)` to override
#' these comparisons, as in [ancova()]. The model excludes rows with missing outcomes.
#' Maximum likelihood requires both outcomes in every arm. Mean bias
#' reduction (Firth logistic regression) uses the `brglm2` package and
#' can estimate the contrast under separation.
#'
#' @param data A completed longitudinal dataset.
#' @param vars A visit-based specification created with [set_vars()].
#' @param visits Character vector of visit labels, in the desired output order.
#'   The default (`NULL`) fits a separate model at every visit present in the data.
#' @param method Either `"ml"` for maximum likelihood or `"firth"` for
#'   mean bias reduction.
#'
#' @return A list with the visit appended to each contrast name, for example
#'   `log_odds_ratio_Week 8` and `log_odds_ratio_alt2_Week 8` for the
#'   second and third groups versus the first. Each element contains `est`, `se`,
#'   and the complete-data residual degrees of freedom `df`. When used
#'   with [analyse()], [pool()] also reports the odds ratio and its interval
#'   by exponentiating the pooled log odds ratio and confidence limits.
#' @export
binary_logistic <- function(data, vars, visits = NULL, method = c("ml", "firth")) {
    method <- match.arg(method)
    validate(vars)
    assert_that(uses_visit(vars), msg = "Binary logistic analysis requires visit-based data.")
    assert_that(
        all(c(vars$visit, vars$group, vars$outcome) %in% names(data)),
        msg = "The visit, group and outcome columns must be present in `data`."
    )
    observed_visits <- as.character(unique(data[[vars$visit]]))
    if (is.null(visits)) visits <- observed_visits
    assert_that(
        is.character(visits) && length(visits) > 0L && !anyNA(visits) &&
            !anyDuplicated(visits) && all(visits %in% observed_visits),
        msg = "Specify distinct visits present in the data."
    )
    group <- data[[vars$group]]
    assert_that(is.factor(group) && nlevels(group) >= 2L,
        msg = "Binary logistic analysis requires a group factor with at least two levels."
    )
    contrasts <- ancova_resolve_contrasts(vars$group_contrasts, levels(group), ancova_group_labels(nlevels(group)))
    fits <- lapply(unname(visits), function(visit) {
        binary_logistic_single(data, vars, visit, method, contrasts)
    })
    result <- unlist(fits, recursive = FALSE)
    assert_that(!anyDuplicated(names(result)), msg = "Contrast and visit names must produce unique parameter names.")
    attr(result, "rbmi_par_meta") <- do.call(rbind, lapply(fits, attr, "rbmi_par_meta"))
    result
}

binary_logistic_single <- function(data, vars, visit, method, contrasts) {
    group <- data[[vars$group]]
    y <- data[[vars$outcome]]
    keep <- which(data[[vars$visit]] == visit & !is.na(y))
    assert_that(
        is.numeric(y) && all(y[keep] %in% 0:1) && !anyNA(group[keep]),
        msg = "Endpoint observations require numeric binary outcomes and known treatment groups."
    )
    endpoint <- data.frame(outcome = y[keep], arm = group[keep])
    cells <- table(endpoint$arm, factor(endpoint$outcome, levels = 0:1))
    assert_that(all(rowSums(cells) > 0L), msg = "All treatment arms must be represented at the endpoint visit.")
    assert_that(nrow(endpoint) > nlevels(group), msg = "Binary logistic analysis requires positive residual degrees of freedom.")
    if (method == "ml") {
        assert_that(all(cells > 0L), msg = "The maximum-likelihood contrast is not estimable. Consider method = 'firth'.")
        fit <- stats::glm(outcome ~ 0 + arm, data = endpoint, family = stats::binomial())
    } else {
        if (!requireNamespace("brglm2", quietly = TRUE)) {
            stop("Install the 'brglm2' package to use method = 'firth'.", call. = FALSE)
        }
        fit <- stats::glm(outcome ~ 0 + arm, data = endpoint, family = stats::binomial(),
            method = brglm2::brglmFit, control = list(type = "AS_mean"))
    }
    assert_that(isTRUE(fit$converged), msg = "The binary logistic regression did not converge.")
    # With one coefficient per arm, beta contains the arm log odds in factor order.
    beta <- stats::coef(fit)
    covariance <- stats::vcov(fit)
    result <- lapply(contrasts, function(contrast) {
        w <- contrast$weights
        list(est = sum(w * beta), se = sqrt(drop(w %*% covariance %*% w)), df = stats::df.residual(fit))
    })
    parameters <- vapply(contrasts, `[[`, character(1), "parameter")
    parameters <- if (is.null(vars$group_contrasts)) sub("^trt", "log_odds_ratio", parameters) else parameters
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
