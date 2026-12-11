# Calculate design vector for the lsmeans

Calculates the design vector as required to generate the lsmean and
standard error. `ls_design_equal` calculates it by applying an equal
weight per covariate combination whilst `ls_design_proportional` applies
weighting proportional to the frequency in which the covariate
combination occurred in the actual dataset. `ls_design_counterfactual`
averages the design matrix of the observed data after fixing the
requested variables.

## Usage

``` r
ls_design_equal(model, data, fix)

ls_design_counterfactual(model, data, fix)

ls_design_proportional(model, data, fix)
```

## Arguments

- model:

  A model created by `lm`.

- data:

  A data.frame containing the raw model variables, see
  [`ls_model_data()`](https://openpharma.github.io/rbmi/reference/ls_model_data.md).

- fix:

  A named list of variables with fixed values

## Details

For `ls_design_equal` and `ls_design_proportional` the reference grid is
constructed from the raw model variables; see
[`ls_grid_values()`](https://openpharma.github.io/rbmi/reference/ls_grid_values.md).
