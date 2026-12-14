# Calculate parametric confidence intervals

Calculates confidence intervals and p-values from a continuous
parametric confidence distribution on the parameter scale.

## Usage

``` r
parametric_ci(point, se, alpha, alternative, qfun, pfun, null = 0, ...)
```

## Arguments

- point:

  The point estimate.

- se:

  The standard error of the point estimate. It is only copied into the
  returned list, so that the pooled results report it alongside the
  estimate, CI and p-value. It does not enter the CI or p-value
  calculation: the scale of the confidence distribution must be passed
  separately through `...` (e.g. as `sd` for
  [`stats::qnorm()`](https://rdrr.io/r/stats/Normal.html) or `scale` for
  [`qstudent()`](https://openpharma.github.io/rbmi/reference/student_t.md)).

- alpha:

  The type 1 error rate, should be a value between 0 and 1.

- alternative:

  a character string specifying the alternative hypothesis, must be one
  of `"two.sided"`, `"greater"` or `"less"`.

- qfun:

  Quantile function of the confidence distribution given the observed
  data. It takes a numeric vector of lower-tail probabilities and
  returns the corresponding confidence limits on the parameter scale.

- pfun:

  CDF of the same confidence distribution given the observed data. It
  takes a candidate parameter value and a `lower.tail` argument. At the
  null value, the lower tail gives the p-value for `"greater"` and the
  upper tail gives the p-value for `"less"`. Compute both tails directly
  for numerical precision.

- null:

  The parameter value under the null hypothesis. Defaults to zero.

- ...:

  Distribution parameters passed to both `qfun` and `pfun`, such as
  `mean`, `sd`, `scale` or `df`. The helper requires lower-tail
  quantiles and ordinary probabilities; do not supply `lower.tail` or
  `log.p` through `...`.

## Value

A list with elements `est` (the supplied point estimate), `ci` (the
ordered lower and upper confidence limits), `se` (the supplied standard
error) and `pvalue` (the p-value for the specified null and alternative
hypotheses).

## Details

`qfun` and `pfun` must describe the distribution of the parameter given
the data (a confidence distribution), not the distribution of the
estimator given the parameter (a sampling distribution). For symmetric
location-scale cases, such as a normal or t distribution centred at
`point` with scale `se`, these are the same, so
[`qnorm()`](https://rdrr.io/r/stats/Normal.html)/[`pnorm()`](https://rdrr.io/r/stats/Normal.html)
or
[`qstudent()`](https://openpharma.github.io/rbmi/reference/student_t.md)/[`pstudent()`](https://openpharma.github.io/rbmi/reference/student_t.md)
can be used directly. They differ for asymmetric distributions; see the
example below.

The supplied functions must describe the same continuous confidence
distribution, with location, scale and any other parameters supplied
through `...` or captured in their environments. For an exact confidence
distribution, evaluating its CDF at the true parameter gives a uniform
probability over repeated samples. This property gives the interval its
nominal coverage and calibrates the p-values. Asymmetric confidence
distributions are supported (compare the example below). A sampling
distribution describes the statistic at a fixed parameter value.
Centring it at the observed estimate can give incorrect coverage and
p-values, as the shifted exponential example below shows.

The p-value for `"greater"` is `pfun(null, lower.tail = TRUE)` and for
`"less"` it is `pfun(null, lower.tail = FALSE)`. The two-sided p-value
is twice the smaller tail probability, capped at one. Here the CDF is
evaluated at the null value under the confidence distribution, rather
than at the observed estimate under a null-centred sampling
distribution.

Consistent with the p-value and with functions such as
[`stats::t.test()`](https://rdrr.io/r/stats/t.test.html), `"greater"`
returns a lower confidence bound (the interval is `(lower, Inf)`) and
`"less"` returns an upper confidence bound (the interval is
`(-Inf, upper)`).

## Examples

``` r
point <- -5
se <- 2
rbmi:::parametric_ci(
    point, se, 0.05, "two.sided", qnorm, pnorm,
    null = -1, mean = point, sd = se
)
#> $est
#> [1] -5
#> 
#> $ci
#> [1] -8.919928 -1.080072
#> 
#> $se
#> [1] 2
#> 
#> $pvalue
#> [1] 0.04550026
#> 

rbmi:::parametric_ci(
    point, se, 0.05, "two.sided", rbmi:::qstudent, rbmi:::pstudent,
    mean = point, scale = se, df = 20
)
#> $est
#> [1] -5
#> 
#> $ci
#> [1] -9.1719269 -0.8280731
#> 
#> $se
#> [1] 2
#> 
#> $pvalue
#> [1] 0.02123355
#> 

# Example for an asymmetric confidence distribution:

# Suppose X = theta + E - 1, with E exponential of rate 1.
# Solving for theta gives x + 1 - E on the parameter scale.
# The lower p quantile uses the upper tail of E.
qconf <- function(p, x) x + 1 - qexp(p, lower.tail = FALSE)
# P(x + 1 - E <= q) = P(E >= x + 1 - q), so the CDF swaps tails.
pconf <- function(q, x, lower.tail = TRUE) {
    pexp(x + 1 - q, lower.tail = !lower.tail)
}

# For comparison, plug x in for theta in the sampling distribution.
# Using the resulting distribution of x + E - 1 gives incorrect inference.
qsampling <- function(p, x) x + qexp(p) - 1
psampling <- function(q, x, lower.tail = TRUE) {
    pexp(q - x + 1, lower.tail = lower.tail)
}

# Simulate estimates at a fixed true theta and check both intervals.
set.seed(123)
theta <- 0
estimates <- theta + rexp(10000) - 1
coverage <- function(qfun, pfun) {
    covered <- vapply(estimates, function(x) {
        ci <- rbmi:::parametric_ci(
            x, 1, 0.05, "two.sided", qfun, pfun, x = x
        )$ci
        ci[1] <= theta && theta <= ci[2]
    }, logical(1))
    mean(covered)
}
c(
    confidence = coverage(qconf, pconf), # about 0.95
    sampling = coverage(qsampling, psampling) # about 0.86
)
#> confidence   sampling 
#>     0.9497     0.8620 
```
