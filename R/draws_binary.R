# Prepare the scheduled data before applying the observed-data likelihood.
prepare_binary_design <- function(data, data_ice, vars) {
    longdata <- longDataConstructor$new(data, vars, outcome = "binary")
    longdata$set_strategies(data_ice)
    dat <- longdata$data
    y <- dat[[vars$outcome]]
    groups <- levels(dat[[vars$group]])
    assert_that(
        all(is.na(y) | y %in% 0:1),
        msg = "Binary outcomes must be numeric 0, 1 or NA."
    )
    assert_that(length(groups) == 2L, msg = "Binary outcomes require two treatment groups.")

    terms <- c(
        if (length(longdata$visits) > 1L) paste(vars$group, vars$visit, sep = "*") else vars$group,
        vars$covariates
    )
    longdata$formula <- as_simple_formula(vars$outcome, terms)
    if (!length(vars$covariates)) {
        cell <- if (length(longdata$visits) > 1L) paste(vars$group, vars$visit, sep = ":") else vars$group
        longdata$formula <- stats::reformulate(cell, response = vars$outcome, intercept = FALSE)
    }
    predictors <- stats::delete.response(stats::terms(longdata$formula, data = dat))
    frame <- stats::model.frame(predictors, dat, na.action = stats::na.fail)
    design <- stats::model.matrix(predictors, frame)
    assert_that(all(is.finite(design)), msg = "Binary model predictors must be finite.")
    list(
        data = longdata,
        design = design,
        terms = stats::terms(frame),
        contrasts = attr(design, "contrasts"),
        xlevels = stats::.getXlevels(stats::terms(frame), frame),
        fit_mask = binary_fit_mask(longdata)
    )
}

binary_fit_mask <- function(data) {
    unlist(data$is_mar, use.names = FALSE) &
        !unlist(data$is_missing, use.names = FALSE)
}
