# Implements an Analysis of Covariance (ANCOVA)

Performance analysis of covariance. See
[`ancova()`](https://openpharma.github.io/rbmi/reference/ancova.md) for
full details.

## Usage

``` r
ancova_single(
  data,
  outcome,
  group,
  covariates,
  weights = c("counterfactual", "equal", "proportional_em", "proportional"),
  group_contrasts = NULL
)
```

## Arguments

- data:

  A `data.frame` containing the data to be used in the model.

- outcome:

  Character, the name of the outcome variable in `data`.

- group:

  Character, the name of the group variable in `data`.

- covariates:

  Character vector containing the name of any additional covariates to
  be included in the model as well as any interaction terms.

- weights:

  Character, either `"counterfactual"` (default), `"equal"`,
  `"proportional_em"` or `"proportional"`. Specifies the weighting
  strategy to be used when calculating the lsmeans. See the weighting
  section for more details.

- group_contrasts:

  Optional list specifying bespoke treatment-group contrasts. See
  [`set_vars()`](https://openpharma.github.io/rbmi/reference/set_vars.md)
  and
  [`ancova()`](https://openpharma.github.io/rbmi/reference/ancova.md)
  for details. If `NULL` (default) a contrast of each non-reference
  group versus the reference group is calculated.

## Details

- `group` must be a factor variable with two or more levels, all of
  which must be observed in the data.

- `outcome` must be a continuous numeric variable.

The group levels are mapped to a fixed set of labels (`ref`, `alt`,
`alt2`, ...) based on the factor level ordering; see
[`ancova()`](https://openpharma.github.io/rbmi/reference/ancova.md) for
the resulting naming scheme.

## Reserved Variable Names

This function uses `"rbmiGroup"` as an internal variable name. If your
dataset contains a variable with this name, the function will error.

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

## See also

[`ancova()`](https://openpharma.github.io/rbmi/reference/ancova.md)

## Examples

``` r
if (FALSE) { # \dontrun{
iris2 <- iris[ iris$Species %in% c("versicolor", "virginica"), ]
iris2$Species <- factor(iris2$Species)
ancova_single(iris2, "Sepal.Length", "Species", c("Petal.Length * Petal.Width"))
} # }
```
