# Prepare the scheduled data before applying the observed-data likelihood.
binary_model_formula <- function(longdata) {
    vars <- longdata$vars
    dat <- longdata$data
    y <- dat[[vars$outcome]]
    groups <- levels(dat[[vars$group]])
    assert_that(
        all(is.na(y) | y %in% 0:1),
        msg = "Binary outcomes must be numeric 0, 1 or NA."
    )
    assert_that(length(groups) >= 2L, msg = "Binary outcomes require at least two treatment groups.")

    if (length(longdata$visits) == 1L) {
        return(as_simple_formula(vars$outcome, c(vars$group, vars$covariates)))
    }
    longdata$formula
}

binary_fit_mask <- function(data) {
    unlist(data$is_mar, use.names = FALSE) &
        !unlist(data$is_missing, use.names = FALSE)
}
