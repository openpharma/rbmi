#' Least Square Means
#'
#'
#' Estimates the least square means from a linear model. The exact implementation
#' / interpretation depends on the weighting scheme; see the weighting section for more
#' information.
#'
#'
#' @section Weighting:
#'
#' ### Counterfactual
#'
#' For `weights = "counterfactual"` (the default) the lsmeans are obtained by
#' taking the average of the predicted values for each patient after assigning all patients
#' to each arm in turn.
#' This approach is equivalent to standardization or g-computation.
#' In comparison to `emmeans` this approach is equivalent to:
#' ```
#' emmeans::emmeans(model, specs = "<treatment>", counterfactual = "<treatment>")
#' ```
#' Note that to ensure backwards compatibility with previous versions of `rbmi`
#' `weights = "proportional"` is an alias for `weights = "counterfactual"`.
#' To get results consistent with `emmeans`'s `weights = "proportional"`
#' please use `weights = "proportional_em"`.
#'
#' ### Equal
#'
#' For `weights = "equal"` the lsmeans are obtained by taking the model fitted
#' value of a hypothetical patient whose covariates are defined as follows:
#' - Continuous covariates are set to `mean(X)`
#' - Dummy categorical variables are set to `1/N` where `N` is the number of levels
#' - Continuous * continuous interactions are set to `mean(X) * mean(Y)`
#' - Continuous * categorical interactions are set to `mean(X) * 1/N`
#' - Dummy categorical * categorical interactions are set to `1/N * 1/M`
#'
#' In comparison to `emmeans` this approach is equivalent to:
#' ```
#' emmeans::emmeans(model, specs = "<treatment>", weights = "equal")
#' ```
#'
#' ### Proportional
#'
#' For `weights = "proportional_em"` the lsmeans are obtained as per `weights = "equal"`
#' except instead of weighting each observation equally they are weighted by the proportion
#' in which the given combination of categorical values occurred in the data.
#' In comparison to `emmeans` this approach is equivalent to:
#' ```
#' emmeans::emmeans(model, specs = "<treatment>", weights = "proportional")
#' ```
#' Note that this is not to be confused with `weights = "proportional"` which is an alias
#' for `weights = "counterfactual"`.
#'
#' ### Variables used as both continuous and categorical
#'
#' For `weights = "equal"` and `weights = "proportional_em"`, a numeric variable that
#' enters the model both directly and via a categorical transformation (e.g.
#' `age + cut(age, ...)`) does not have a well-defined reference value, so an error is
#' thrown. Note that this differs from `emmeans`, which instead treats every unique
#' observed value of such a variable as a separate level. In this case either create
#' the derived variable in the data before fitting the model or use
#' `weights = "counterfactual"`.
#'
#' A numeric variable that is only used inside a categorical transformation
#' (e.g. `age` in `cut(age, 3)`) is treated as categorical: the reference grid
#' contains each of its distinct observed values. With `weights = "equal"`, each
#' distinct value therefore gets the same weight, rather than each category of
#' `cut()`. This matches `emmeans(..., nesting = NULL)`; plain `emmeans()` can
#' give different results here because it also assumes that such a variable is
#' nested within the other factors.
#'
#' @section Fixing:
#'
#' Regardless of the weighting scheme any named arguments passed via `...` will
#' fix the value of the covariate to the specified value.
#' For example, `lsmeans(model, trt = "A")` will fix the dummy variable `trtA` to 1
#' for all patients (real or hypothetical) when calculating the lsmeans.
#'
#' See the references for similar implementations as done in SAS and
#' in R via the `emmeans` package.
#'
#' @param model A model created by `lm`.
#' @param ... Fixes specific variables to specific values i.e.
#' `trt = 1` or `age = 50`. The name of the argument must be the name
#' of the variable within the dataset.
#' @param .weights Character, either `"counterfactual"` (default), `"equal"`,
#' `"proportional_em"` or `"proportional"`.
#' Specifies the weighting strategy to be used when calculating the lsmeans.
#' See the weighting section for more details.
#' @param .data Optional data.frame containing the raw (untransformed) variables
#' used to fit `model`. Required when the model formula contains transformed
#' covariates (e.g. `log(age)` or `factor(region)`). Defaults to `model$model`.
#'
#' @references \url{https://CRAN.R-project.org/package=emmeans}
#' @references \url{https://documentation.sas.com/doc/en/pgmsascdc/9.4_3.3/statug/statug_glm_details41.htm}
#' @examples
#' \dontrun{
#' mod <- lm(Sepal.Length ~ Species + Petal.Length, data = iris)
#' lsmeans(mod)
#' lsmeans(mod, Species = "virginica")
#' lsmeans(mod, Species = "versicolor")
#' lsmeans(mod, Species = "versicolor", Petal.Length = 1)
#' }
#' @importFrom stats model.matrix terms
lsmeans <- function(
    model,
    ...,
    .weights = c("counterfactual", "equal", "proportional_em", "proportional"),
    .data = NULL
) {
    .weights <- match.arg(arg = .weights)
    fix <- list(...)

    model_vars <- attr(terms(as.formula(model)), "term.labels")

    covars <- union(
        extract_covariates(model_vars),
        all.vars(stats::delete.response(terms(model)))
    )
    for (var in names(fix)) {
        assert_that(
            var %in% covars,
            msg = sprintf("Variable `%s` was not used in the model", var)
        )
    }

    if (.weights == "proportional") {
        message(
            paste(
                "NOTE: The `proportional` weighting scheme is an alias for `counterfactual`",
                "and will be deprecated in the future. Please use `proportional_em` or",
                "`counterfactual` as appropriate instead.",
                sep = " "
            )
        )
    }

    grid_data <- ls_model_data(model, .data)
    design_fun <- switch(
        .weights,
        counterfactual = ls_design_counterfactual,
        proportional = ls_design_counterfactual,
        equal = ls_design_equal,
        proportional_em = ls_design_proportional
    )
    design <- design_fun(model, grid_data, fix)

    beta <- coef(model)
    # Only coefficients with a non-zero design entry contribute to the lsmeans, so
    # aliased (NA) coefficients are only a problem if their entry is non-zero.
    # Entries that do not contribute (e.g. dummies of non-fixed levels) are exactly
    # zero, so test against zero rather than a tolerance: any tolerance would
    # silently drop covariates measured on a small scale (e.g. a mean of 1e-10).
    required <- design != 0
    assert_that(
        !anyNA(beta[required]),
        msg = sprintf(
            paste(
                "Unable to calculate the lsmeans as the model is rank-deficient",
                "(aliased coefficients: %s)"
            ),
            paste0(names(beta)[required & is.na(beta)], collapse = ", ")
        )
    )
    design <- design[required]
    beta <- matrix(beta[required], nrow = 1)
    vcov_mod <- vcov(model)[required, required, drop = FALSE]
    list(
        est = as.vector(beta %*% design),
        se = as.vector(sqrt(t(design) %*% vcov_mod %*% design)),
        df = df.residual(model)
    )
}


#' Raw data used to fit a model
#'
#' Returns the raw (untransformed) model variables for the observations used to
#' fit `model`, with character variables converted to factors.
#'
#' @param model A model created by `lm`.
#' @param data Optional data.frame of raw data passed to `lm`. If `NULL`,
#'   `model$model` is used.
#' @return A data.frame with one column per raw predictor variable.
#' @keywords internal
ls_model_data <- function(model, data = NULL) {
    vars <- all.vars(stats::delete.response(terms(model)))
    if (is.null(data)) {
        data <- model$model
    } else {
        data <- as.data.frame(data)
        if (!is.null(model$na.action)) {
            data <- data[-model$na.action, , drop = FALSE]
        }
    }
    missing_vars <- setdiff(vars, names(data))
    assert_that(
        length(missing_vars) == 0,
        msg = sprintf(
            paste(
                "Unable to find the raw model variable(s) %s; please supply the",
                "data used to fit the model via `.data`"
            ),
            paste0("`", missing_vars, "`", collapse = ", ")
        )
    )
    assert_that(
        nrow(data) == nrow(model$model),
        msg = "`.data` must be the data used to fit the model"
    )
    char2fct(data[, vars, drop = FALSE])
}


#' Covariate values for an lsmeans reference grid
#'
#' Determines the values that each raw model variable takes in the reference grid
#' used by `ls_design_equal()` and `ls_design_proportional()`:
#'
#' - Fixed variables take their fixed value.
#' - Factor and logical variables take each of their observed values.
#' - Numeric variables that only enter the model via categorical terms (e.g.
#'   `factor(region)`) take each of their observed values.
#' - Other numeric variables take their mean. Any transformation in the formula
#'   (e.g. `log(age)`) is applied to the mean.
#'
#' Numeric variables used in both numeric and categorical terms (e.g.
#' `age + cut(age, ...)`) do not have a well-defined reference value and result
#' in an error.
#'
#' @param model A model created by `lm`.
#' @param data A data.frame as returned by `ls_model_data()`.
#' @param fix A named list of variables with fixed values.
#' @return A list with elements `values` (a named list of grid values for each
#'   variable) and `categorical` (names of the non-fixed categorical variables).
#' @keywords internal
ls_grid_values <- function(model, data, fix) {
    tt <- stats::delete.response(terms(model))
    frame_vars <- rownames(attr(tt, "factors"))
    frame_raw_vars <- lapply(frame_vars, function(x) all.vars(str2lang(x)))
    frame_is_categorical <- frame_vars %in% names(model$xlevels)

    values <- list()
    categorical <- character(0)
    for (var in names(data)) {
        x <- data[[var]]
        if (var %in% names(fix)) {
            values[[var]] <- if (is.factor(x)) {
                factor(fix[[var]], levels = levels(x))
            } else {
                fix[[var]]
            }
            next
        }
        if (is.factor(x)) {
            values[[var]] <- factor(levels(droplevels(x)), levels = levels(x))
            categorical <- c(categorical, var)
            next
        }
        if (is.logical(x)) {
            values[[var]] <- sort(unique(x))
            categorical <- c(categorical, var)
            next
        }
        assert_that(
            is.numeric(x),
            msg = sprintf("Variable `%s` has an unsupported data type", var)
        )
        uses <- vapply(frame_raw_vars, function(v) var %in% v, logical(1))
        used_categorical <- frame_is_categorical[uses]
        if (length(used_categorical) > 0 && all(used_categorical)) {
            values[[var]] <- sort(unique(x))
            categorical <- c(categorical, var)
        } else if (any(used_categorical)) {
            stop(sprintf(
                paste(
                    "Variable `%s` is used both as a continuous and a categorical",
                    "covariate (%s). The lsmeans cannot determine a reference value",
                    "for it with `weights = \"equal\"` or `\"proportional_em\"`;",
                    "please create the derived variable in your data or use",
                    "`weights = \"counterfactual\"`"
                ),
                var,
                paste0("`", frame_vars[uses], "`", collapse = ", ")
            ))
        } else {
            values[[var]] <- mean(x)
        }
    }
    list(values = values, categorical = categorical)
}


#' Design matrix for an lsmeans reference grid
#'
#' Expands the grid values from `ls_grid_values()` into all combinations and
#' evaluates the model terms on them, using the terms, factor levels and
#' contrasts of the fitted model (so that e.g. `poly()` and `scale()` are
#' evaluated consistently with the original fit).
#'
#' @param model A model created by `lm`.
#' @param values A named list of grid values, see `ls_grid_values()`.
#' @return A list with elements `grid` (the data.frame of covariate
#'   combinations) and `design` (the corresponding model matrix).
#' @keywords internal
ls_grid_design <- function(model, values) {
    grid <- expand.grid(values, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    design <- ls_model_matrix(model, grid)
    assert_that(
        nrow(design) == nrow(grid),
        msg = "Unable to evaluate the model terms for the lsmeans reference grid"
    )
    list(grid = grid, design = design)
}


#' Model matrix for new data
#'
#' Evaluates the model terms on `data` using the terms, factor levels and
#' contrasts of the fitted model. Contrasts set on the factors in `data` itself
#' are removed first: the model's contrasts replace them, and otherwise
#' `model.frame()` warns that they were dropped.
#'
#' @param model A model created by `lm`.
#' @param data A data.frame containing the raw model variables.
#' @return The model matrix.
#' @keywords internal
ls_model_matrix <- function(model, data) {
    for (var in names(data)) {
        attr(data[[var]], "contrasts") <- NULL
    }
    stats::model.matrix(
        stats::delete.response(terms(model)),
        data = data,
        xlev = model$xlevels,
        contrasts.arg = model$contrasts
    )
}


#' Calculate design vector for the lsmeans
#'
#' Calculates the design vector as required to generate the lsmean
#' and standard error. `ls_design_equal` calculates it by
#' applying an equal weight per covariate combination whilst
#' `ls_design_proportional` applies weighting proportional
#' to the frequency in which the covariate combination occurred
#' in the actual dataset. `ls_design_counterfactual` averages the
#' design matrix of the observed data after fixing the requested variables.
#'
#' For `ls_design_equal` and `ls_design_proportional` the reference grid is
#' constructed from the raw model variables; see `ls_grid_values()`.
#'
#' @param model A model created by `lm`.
#' @param data A data.frame containing the raw model variables, see
#'   `ls_model_data()`.
#' @param fix A named list of variables with fixed values
#' @name ls_design
#' @keywords internal
ls_design_equal <- function(model, data, fix) {
    assert_that(
        is.data.frame(data),
        is.list(fix),
        all(names(fix) %in% colnames(data)),
        all(vapply(fix, length, numeric(1)) == 1)
    )
    grid_values <- ls_grid_values(model, data, fix)
    grid_design <- ls_grid_design(model, grid_values$values)
    colMeans(grid_design$design)
}


#' @rdname ls_design
ls_design_counterfactual <- function(model, data, fix) {
    assert_that(
        is.data.frame(data),
        is.list(fix),
        all(names(fix) %in% colnames(data)),
        all(vapply(fix, length, numeric(1)) == 1)
    )
    for (var in names(fix)) {
        if (is.factor(data[[var]])) {
            data[[var]] <- factor(fix[[var]], levels = levels(data[[var]]))
        } else {
            data[[var]] <- fix[[var]]
        }
    }
    colMeans(ls_model_matrix(model, data))
}


#' @rdname ls_design
ls_design_proportional <- function(model, data, fix) {
    assert_that(
        is.data.frame(data),
        is.list(fix),
        all(names(fix) %in% colnames(data)),
        all(vapply(fix, length, numeric(1)) == 1)
    )
    grid_values <- ls_grid_values(model, data, fix)
    grid_design <- ls_grid_design(model, grid_values$values)

    categorical <- grid_values$categorical
    if (length(categorical) == 0) {
        return(colMeans(grid_design$design))
    }
    counts <- table(data[categorical])
    grid_cells <- as.matrix(
        data.frame(lapply(grid_design$grid[categorical], as.character))
    )
    wgts <- as.vector(counts[grid_cells])
    colSums(grid_design$design * (wgts / sum(wgts)))
}
