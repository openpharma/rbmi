# Design matrix for an lsmeans reference grid

Expands the grid values from
[`ls_grid_values()`](https://openpharma.github.io/rbmi/reference/ls_grid_values.md)
into all combinations and evaluates the model terms on them, using the
terms, factor levels and contrasts of the fitted model (so that e.g.
[`poly()`](https://rdrr.io/r/stats/poly.html) and
[`scale()`](https://rdrr.io/r/base/scale.html) are evaluated
consistently with the original fit).

## Usage

``` r
ls_grid_design(model, values)
```

## Arguments

- model:

  A model created by `lm`.

- values:

  A named list of grid values, see
  [`ls_grid_values()`](https://openpharma.github.io/rbmi/reference/ls_grid_values.md).

## Value

A list with elements `grid` (the data.frame of covariate combinations)
and `design` (the corresponding model matrix).
