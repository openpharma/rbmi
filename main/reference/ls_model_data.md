# Raw data used to fit a model

Returns the raw (untransformed) model variables for the observations
used to fit `model`, with character variables converted to factors.

## Usage

``` r
ls_model_data(model, data = NULL)
```

## Arguments

- model:

  A model created by `lm`.

- data:

  Optional data.frame of raw data passed to `lm`. If `NULL`,
  `model$model` is used.

## Value

A data.frame with one column per raw predictor variable.
