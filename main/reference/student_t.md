# Student t distribution with location and scale

Quantile and cumulative distribution functions for a location-scale
Student t distribution. These extend
[`stats::qt()`](https://rdrr.io/r/stats/TDist.html) and
[`stats::pt()`](https://rdrr.io/r/stats/TDist.html) with location and
scale parameters, rather than a noncentrality parameter.

## Usage

``` r
qstudent(p, df, mean = 0, scale = 1, ...)

pstudent(q, df, mean = 0, scale = 1, ...)
```

## Arguments

- p:

  A numeric vector of probabilities.

- df:

  Degrees of freedom, passed to
  [`stats::qt()`](https://rdrr.io/r/stats/TDist.html) or
  [`stats::pt()`](https://rdrr.io/r/stats/TDist.html).

- mean:

  The location parameter. This is the mean when `df > 1`.

- scale:

  A positive scale parameter. This differs from the standard deviation,
  which is `scale * sqrt(df / (df - 2))` when `df > 2`.

- ...:

  Additional arguments passed to
  [`stats::qt()`](https://rdrr.io/r/stats/TDist.html) or
  [`stats::pt()`](https://rdrr.io/r/stats/TDist.html), such as
  `lower.tail` and `log.p`.

- q:

  A numeric vector of quantiles.

## Value

A numeric vector of quantiles (`qstudent`) or cumulative probabilities
(`pstudent`).
