# Covariate values for an lsmeans reference grid

Determines the values that each raw model variable takes in the
reference grid used by
[`ls_design_equal()`](https://openpharma.github.io/rbmi/reference/ls_design.md)
and
[`ls_design_proportional()`](https://openpharma.github.io/rbmi/reference/ls_design.md):

## Usage

``` r
ls_grid_values(model, data, fix)
```

## Arguments

- model:

  A model created by `lm`.

- data:

  A data.frame as returned by
  [`ls_model_data()`](https://openpharma.github.io/rbmi/reference/ls_model_data.md).

- fix:

  A named list of variables with fixed values.

## Value

A list with elements `values` (a named list of grid values for each
variable) and `categorical` (names of the non-fixed categorical
variables).

## Details

- Fixed variables take their fixed value.

- Factor and logical variables take each of their observed values.

- Numeric variables that only enter the model via categorical terms
  (e.g. `factor(region)`) take each of their observed values.

- Other numeric variables take their mean. Any transformation in the
  formula (e.g. `log(age)`) is applied to the mean.

Numeric variables used in both numeric and categorical terms (e.g.
`age + cut(age, ...)`) do not have a well-defined reference value and
result in an error.
