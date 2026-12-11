# Build the ANCOVA contrast design matrix

Creates one row per treatment-group level containing the coding of the
`rbmiGroup` main effect, using the contrast coding of the fitted model.
As `rbmiGroup` must only enter the model as a main effect, the intercept
and all covariate columns are identical across group levels and cancel
in any sum-to-zero contrast, so they are omitted.

## Usage

``` r
ancova_contrast_design(model)
```

## Arguments

- model:

  A fitted `lm` model containing the internal `rbmiGroup` factor.

## Value

A numeric matrix with one row per `rbmiGroup` level and one column per
`rbmiGroup` coefficient.
