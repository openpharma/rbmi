# Extract Unique Variable Names from Model Interaction Terms

Splits a character vector of main-effect and interaction terms on `*`
and `:`, trims whitespace, and returns the unique variable names. Other
formula operators are not parsed.

## Usage

``` r
extract_covariates(x)
```

## Arguments

- x:

  A `character` vector of variable and interaction term strings (e.g.,
  `c("v1", "v2*v3", "v1:v2")`), or `NULL`.

## Value

A `character` vector of unique, whitespace-trimmed variable names, or
`NULL` if `x` is `NULL`.

## Examples

``` r
extract_covariates(c("age", "sex"))
#> [1] "age" "sex"
extract_covariates(c("v1", "v2", "v2*v3", "v1:v2"))
#> [1] "v1" "v2" "v3"
extract_covariates(c(" age * sex ", "bmi:height"))
#> [1] "age"    "sex"    "bmi"    "height"
extract_covariates(c("age + sex", "bmi:height")) # "age + sex" is not split
#> [1] "age + sex" "bmi"       "height"   
```
