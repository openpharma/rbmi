# Least Square Means

Estimates the least square means from a linear model. The exact
implementation / interpretation depends on the weighting scheme; see the
weighting section for more information.

## Usage

``` r
lsmeans(
  model,
  ...,
  .weights = c("counterfactual", "equal", "proportional_em", "proportional"),
  .data = NULL
)
```

## Arguments

- model:

  A model created by `lm`.

- ...:

  Fixes specific variables to specific values i.e. `trt = 1` or
  `age = 50`. The name of the argument must be the name of the variable
  within the dataset.

- .weights:

  Character, either `"counterfactual"` (default), `"equal"`,
  `"proportional_em"` or `"proportional"`. Specifies the weighting
  strategy to be used when calculating the lsmeans. See the weighting
  section for more details.

- .data:

  Optional data.frame containing the raw (untransformed) variables used
  to fit `model`. Required when the model formula contains transformed
  covariates (e.g. `log(age)` or `factor(region)`). Defaults to
  `model$model`.

## Weighting

### Counterfactual

For `weights = "counterfactual"` (the default) the lsmeans are obtained
by taking the average of the predicted values for each patient after
assigning all patients to each arm in turn. This approach is equivalent
to standardization or g-computation. In comparison to `emmeans` this
approach is equivalent to:

    emmeans::emmeans(model, specs = "<treatment>", counterfactual = "<treatment>")

Note that to ensure backwards compatibility with previous versions of
`rbmi` `weights = "proportional"` is an alias for
`weights = "counterfactual"`. To get results consistent with `emmeans`'s
`weights = "proportional"` please use `weights = "proportional_em"`.

### Equal

For `weights = "equal"` the lsmeans are obtained by taking the model
fitted value of a hypothetical patient whose covariates are defined as
follows:

- Continuous covariates are set to `mean(X)`

- Dummy categorical variables are set to `1/N` where `N` is the number
  of levels

- Continuous \* continuous interactions are set to `mean(X) * mean(Y)`

- Continuous \* categorical interactions are set to `mean(X) * 1/N`

- Dummy categorical \* categorical interactions are set to `1/N * 1/M`

In comparison to `emmeans` this approach is equivalent to:

    emmeans::emmeans(model, specs = "<treatment>", weights = "equal")

### Proportional

For `weights = "proportional_em"` the lsmeans are obtained as per
`weights = "equal"` except instead of weighting each observation equally
they are weighted by the proportion in which the given combination of
categorical values occurred in the data. In comparison to `emmeans` this
approach is equivalent to:

    emmeans::emmeans(model, specs = "<treatment>", weights = "proportional")

Note that this is not to be confused with `weights = "proportional"`
which is an alias for `weights = "counterfactual"`.

### Variables used as both continuous and categorical

For `weights = "equal"` and `weights = "proportional_em"`, a numeric
variable that enters the model both directly and via a categorical
transformation (e.g. `age + cut(age, ...)`) does not have a well-defined
reference value, so an error is thrown. Note that this differs from
`emmeans`, which instead treats every unique observed value of such a
variable as a separate level. In this case either create the derived
variable in the data before fitting the model or use
`weights = "counterfactual"`.

A numeric variable that is only used inside a categorical transformation
(e.g. `age` in `cut(age, 3)`) is treated as categorical: the reference
grid contains each of its distinct observed values. With
`weights = "equal"`, each distinct value therefore gets the same weight,
rather than each category of [`cut()`](https://rdrr.io/r/base/cut.html).
This matches `emmeans(..., nesting = NULL)`; plain `emmeans()` can give
different results here because it also assumes that such a variable is
nested within the other factors.

## Fixing

Regardless of the weighting scheme any named arguments passed via `...`
will fix the value of the covariate to the specified value. For example,
`lsmeans(model, trt = "A")` will fix the dummy variable `trtA` to 1 for
all patients (real or hypothetical) when calculating the lsmeans.

See the references for similar implementations as done in SAS and in R
via the `emmeans` package.

## References

<https://CRAN.R-project.org/package=emmeans>

<https://documentation.sas.com/doc/en/pgmsascdc/9.4_3.3/statug/statug_glm_details41.htm>

## Examples

``` r
if (FALSE) { # \dontrun{
mod <- lm(Sepal.Length ~ Species + Petal.Length, data = iris)
lsmeans(mod)
lsmeans(mod, Species = "virginica")
lsmeans(mod, Species = "versicolor")
lsmeans(mod, Species = "versicolor", Petal.Length = 1)
} # }
```
