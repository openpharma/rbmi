# Model matrix for new data

Evaluates the model terms on `data` using the terms, factor levels and
contrasts of the fitted model. Contrasts set on the factors in `data`
itself are removed first: the model's contrasts replace them, and
otherwise [`model.frame()`](https://rdrr.io/r/stats/model.frame.html)
warns that they were dropped.

## Usage

``` r
ls_model_matrix(model, data)
```

## Arguments

- model:

  A model created by `lm`.

- data:

  A data.frame containing the raw model variables.

## Value

The model matrix.
