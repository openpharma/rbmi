# Compute a single ANCOVA linear contrast

Evaluates a linear contrast over the group levels as a linear
combination of the model coefficients. The group-level weights are
applied to the `rbmiGroup` coding rows, so the result is independent of
the active `contrasts` coding.

## Usage

``` r
ancova_linear_contrast(weights, beta, vcov_mod, df_res, contrast_design)
```

## Arguments

- weights:

  Numeric weight vector over the group levels (factor order), summing to
  zero.

- beta:

  Numeric vector of model coefficients.

- vcov_mod:

  Variance-covariance matrix of the model coefficients.

- df_res:

  Residual degrees of freedom.

- contrast_design:

  Numeric matrix with one row per group level and one column per
  `rbmiGroup` coefficient, as returned by
  [`ancova_contrast_design()`](https://openpharma.github.io/rbmi/reference/ancova_contrast_design.md).

## Value

A list with elements `est`, `se` and `df`.

## Details

A required coefficient that is missing, aliased (`NA`) or absent from
the variance-covariance matrix indicates a rank-deficient design and
triggers an error rather than a silently dropped term.
