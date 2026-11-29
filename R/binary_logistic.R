#' Fit a treatment-only logistic regression at a scheduled visit
#'
#' Use this callback with [analyse()] for a two-arm binary endpoint.
#' The contrast compares the odds of response in `treatment` with the
#' odds in `comparator`. The model excludes rows with missing outcomes.
#' Maximum likelihood requires both outcomes in both arms. Mean bias
#' reduction (Firth logistic regression) uses the `brglm2` package and
#' can estimate the contrast under separation.
#'
#' @param data A completed longitudinal dataset.
#' @param vars A visit-based specification created with [set_vars()].
#' @param visit A single visit label.
#' @param treatment,comparator The treatment and comparator group labels.
#' @param method Either `"ml"` for maximum likelihood or `"firth"` for
#'   mean bias reduction.
#'
#' @return A list with a `log_odds_ratio` element containing `est`, `se`,
#'   and the complete-data residual degrees of freedom `df`. When used
#'   with [analyse()], [pool()] also reports the odds ratio and its interval
#'   by exponentiating the pooled log odds ratio and confidence limits.
#' @export
binary_logistic <- function(data, vars, visit, treatment, comparator, method = c("ml", "firth")) {
    method <- match.arg(method)
    validate(vars)
    assert_that(uses_visit(vars), msg = "Binary logistic analysis requires visit-based data.")
    assert_that(
        all(c(vars$visit, vars$group, vars$outcome) %in% names(data)),
        msg = "The visit, group and outcome columns must be present in `data`."
    )
    assert_that(
        assertthat::is.string(visit) && visit %in% data[[vars$visit]],
        msg = "Specify a single visit present in `data`."
    )
    group <- data[[vars$group]]
    assert_that(
        assertthat::is.string(treatment) && assertthat::is.string(comparator) &&
            treatment != comparator && setequal(c(treatment, comparator), group[!is.na(group)]),
        msg = "Specify the two distinct treatment and comparator group labels."
    )
    y <- data[[vars$outcome]]
    keep <- which(data[[vars$visit]] == visit & !is.na(y))
    assert_that(
        is.numeric(y) && all(y[keep] %in% 0:1) && !anyNA(group[keep]),
        msg = "Endpoint observations require numeric binary outcomes and known treatment groups."
    )
    endpoint <- data.frame(outcome = y[keep], active = as.integer(group[keep] == treatment))
    cells <- table(factor(endpoint$active, levels = 0:1), factor(endpoint$outcome, levels = 0:1))
    assert_that(all(rowSums(cells) > 0L), msg = "Both treatment arms must be represented at the endpoint visit.")
    assert_that(nrow(endpoint) > 2L, msg = "Binary logistic analysis requires positive residual degrees of freedom.")
    if (method == "ml") {
        assert_that(all(cells > 0L), msg = "The maximum-likelihood contrast is not estimable. Consider method = 'firth'.")
        fit <- stats::glm(outcome ~ active, data = endpoint, family = stats::binomial())
    } else {
        if (!requireNamespace("brglm2", quietly = TRUE)) {
            stop("Install the 'brglm2' package to use method = 'firth'.", call. = FALSE)
        }
        fit <- stats::glm(outcome ~ active, data = endpoint, family = stats::binomial(),
            method = brglm2::brglmFit, control = list(type = "AS_mean"))
    }
    assert_that(isTRUE(fit$converged), msg = "The binary logistic regression did not converge.")
    list(log_odds_ratio = list(
        est = unname(stats::coef(fit)[["active"]]),
        se = sqrt(stats::vcov(fit)["active", "active"]),
        df = stats::df.residual(fit)
    ))
}

attr(binary_logistic, "transform") <- list(
    transform = exp,
    derivative = exp,
    scale = "odds ratio"
)
