# rbmi (development version)

## New Features

* `draws(outcome = "binary", method = method_bayes())` supports longitudinal binary outcomes with multivariate probit modelling. Use `impute()` for MAR or reference-based imputation and `binary_logistic()` with `analyse()` and `pool()` to report odds ratios from maximum-likelihood or Firth logistic regression.

* `simulate_binary_data()` simulates longitudinal binary outcomes, intercurrent events, and missingness in two-arm trials using latent Gaussian trajectories.

* `method_bayes(lkj_eta = ...)` controls correlation regularization parameter `lkj_eta` for binary models and unstructured continuous models with `prior_cov = "lkj"`. The default remains LKJ(1), i.e. a flat proper prior on the correlation matrix. Larger values shrink the correlation matrix more towards an identity matrix.

* `draws()` with `method_bayes()` now checks R-hat of the saved parameters and of the log posterior `lp__` and warns above 1.05.

* `check_mcmc()`, `check_ess()`, `check_rhat()`, and `check_hmc_diagn()` are now exported for checking a Bayesian Stan fit. They return the ESS, R-hat, and BFMI diagnostics while continuing to warn about potential problems.

* Count outcomes with negative multinomial regression imputation models are now supported. Please see the new counts outcomes vignette, as well as the corresponding new statistical specifications for count outcomes vignette, for an introduction. In addition to new S3 methods and new arguments for existing functions, the analysis function `neg_bin_regression()` conducting negative binomial regression analysis, the simulation function `simulate_count_data()`, as well as the data wrangling function `split_time()` to support more complex time period patterns, have been added. Controlled count imputation strategies are defined with `count_strategy()` and collected with `get_count_strategies()`.

* `draws()` has a new `outcome` argument. By default the outcome type is determined from `vars`: count outcomes are specified with `set_vars(period = , duration = )`.

* New `transform` argument is available in `analyse()` to support transformations that are applied after the pooling of original scale parameters. The corresponding new `scale` argument in `print.pool()` and `as.data.frame.pool()` methods allows to choose the original or transformed scale to look at for the pooled results. Transformations are created with `use_transform()`.

* `print.pool()` now reports the Rubin degrees-of-freedom method for Rubin pooling.

* `analyse()` now collects warnings from any analysis function and reports one summary listing each distinct message and the number of affected imputed datasets, including when running in parallel. Messages are retained in the `rbmi_warnings` attribute of each affected result in `$results`. This avoids repeated warnings.

* Refactored the internal `parametric_ci()` helper to accept confidence
  distribution functions on the parameter scale, shared distribution parameters
  through `...`, and an explicit null value. Added internal location-scale
  Student t distribution functions. Normal pooling with a zero standard error now
  follows `qnorm()` and `pnorm()` directly. (#512)

## Bug Fixes

* **Breaking change:** one-sided confidence intervals from `pool()` now point in the same direction as the hypothesis test, consistent with `stats::t.test()`. With `alternative = "greater"` the interval is now `(lower, Inf)` and with `alternative = "less"` it is `(-Inf, upper)`. Previously the directions were swapped, so that a one-sided interval could contain the null value even though the corresponding one-sided p-value was significant (and vice versa). This affects all pooling methods (Rubin's rules, jackknife and bootstrap). The direction swap leaves p-values, point estimates, standard errors and two-sided results unchanged. One-sided confidence limits from previous versions will differ. (#635)

* Percentile bootstrap p-values for mixed-sign draws without zeros now invert the type-6 quantile by direct interpolation when the draws bracketing zero are finite. This removes discrepancies near the test cutoff due to root-finding tolerance. Percentile p-values may change slightly (confidence limits do not change). (#635)

* `simulate_data()` now supports trials with baseline and a single follow-up visit. It validates that each arm has finite numeric means, a finite symmetric positive-definite covariance matrix, a positive integer sample size, and at least one follow-up visit. It now accepts an optional `transform_sigma` function to transform each arm's covariance matrix before simulation.

* Bayesian controls now default to `init = "auto"`, preserving the existing model-specific defaults. Count models honour custom Stan initial values and reject explicit `init = "mmrm"`. Draws print the resolved initialisation setting.

* Bayesian imputation models now report informative errors naming unidentified model terms when the design matrix is rank deficient among cells with observed outcomes (continuous models) or positive counts (count models).

* `scalerConstructor` previously failed when applied to a matrix instead of a `data.frame`. This is fixed now.

* Previously, ordered or custom-coded treatment factors were incorrectly imputed under reference-based imputation. This is fixed now.

* `method_bayes(covariance = "cs")` and `method_bayes(covariance = "csh")` now allow negative correlations down to `-1 / (n_visits - 1)`. Previously, integer division in the Stan models restricted the correlation to be non-negative for three or more visits, so `draws()` failed whenever the MMRM estimate was negative. (#610)
* `draws()` now reports an informative error when Stan fails to start sampling, instead of failing later with "second argument must be a list". (#610)
* With `method_bayes(same_cov = FALSE)` and a structured covariance (`"ad"`, `"adh"`, `"ar1"`, `"ar1h"`, `"cs"`, `"csh"`, `"toep"`, `"toeph"`), the group-specific prior parameters were assigned in alphabetical order of the treatment groups instead of the order of the factor levels. If the levels were not in alphabetical order (e.g. `c("PBO", "ACT")`), each group's covariance prior was centred on another group's MMRM estimate. This biased the posterior covariance and therefore the imputations, most strongly for small groups with different variances. Results of such analyses differ from previous versions. (#609)
* With `control_bayes(init = "mmrm")`, the default for a single chain, only the regression coefficients previously started at the MMRM estimates: the covariance parameters were passed to Stan in the wrong names and shapes, so `rstan` silently started them at random values. All parameters of every covariance structure now start at the MMRM estimates. As a consequence, results of `method_bayes()` with `init = "mmrm"` differ from previous versions for the same seed, within Monte Carlo error. (#609)
* `control_bayes()` now warns when `init = "mmrm"` is combined with more than one chain, as all chains then start at the same values, which makes convergence diagnostics such as R-hat less reliable. (#609)
* `method_bayes()` with the `"ad"`, `"adh"`, `"toep"` or `"toeph"` covariance structure failed for data with only two visits, because the correlation prior parameters reached Stan in the wrong shape. This is fixed now. (#613)
* Percentile bootstrap p-values now use the outer edges of the type-6 quantile plateau at zero when multiple bootstrap estimates are exactly zero. Previously the edges were swapped, which could report a small two-sided p-value even when the confidence interval was `[0, 0]`. Both tails are now computed directly from integer counts, so p-values are exactly invariant to the sign of the contrast. (#616)
* `getStrategies(MAR = ...)` now gives an error. Previously the supplied function was silently ignored and the built-in MAR strategy was used instead. To use your own strategy, give it a different name, e.g. `getStrategies(MYMAR = ...)`. (#620)
* `ancova()` now works with covariates that are transformed in the model formula, such as `factor(region)`, `cut(age, 3)`, `log(age)` or `poly(age, 2)`. Previously, a term that turns a numeric variable into a factor (e.g. `factor(region)`) always failed, and with `weights = "equal"` or `weights = "proportional_em"` any transformed or logical covariate failed. In addition, for a covariate factor with custom contrasts (e.g. set with `contrasts()`), `weights = "equal"` gave wrong least squares means and `weights = "proportional_em"` failed. Results of all other models are unchanged. (#626, #627)
* Compiled Stan models are now kept in memory for the rest of the R session and re-used. Previously, requesting the same model again while an earlier copy was still loaded made `rstan` recompile it ("recompiling to avoid crashing R session"), which needlessly increased run times. (#634)
* Getting a Stan model no longer leaves `.Random.seed` set to `NULL` when no random seed existed beforehand, which previously caused a warning on the next random draw.
* Previously, low BFMI diagnostic values in multiple chain `draw` usage never triggered the "lack of efficiency" in the HMC sampler checks (via internal function `check_hmc_diagn`). This is fixed now. (#650)

## Miscellaneous

* Export`extract_covariates()`(#652).

* The minimum required R version is now 4.3.0. Examples, tests and scripts use the native pipe instead of magrittr pipes. (#630)

* `method_bayes()` now requires `rstan` (>= 2.32.0).

* Fixed minor reproducibility issue with vignettes

# rbmi 1.7.1

## Bug Fixes

* Fixed test failures caused by small numerical differences when using MKL. (#604)
* Fixed the FAQ vignette not being available through `vignette("FAQ", package = "rbmi")` (#588).

## Miscellaneous
* Updated e-mail address for Isaac Gravestock.

# rbmi 1.7.0

## New Features

* `pool()` gains a `rubin_df_method` argument. The default `"barnard-rubin"` uses the
  Barnard-Rubin small-sample degrees-of-freedom adjustment, while `"rubin"`
  uses the original approximation from Rubin (1987). (#587)
* `ancova()` now supports the analysis of two or more treatment groups. For more than two
  groups the `ref` / `alt` naming scheme is extended with `alt2`, `alt3`, etc. based on the
  factor levels of `vars$group`; the two-group output is unchanged (`trt`, `lsm_ref`,
  `lsm_alt`) for backwards compatibility. `set_vars()` gained a `group_contrasts` argument
  allowing users to specify a bespoke set of treatment-group contrasts for `ancova()`. By
  default a contrast of each non-reference group versus the reference group is estimated.
  Custom contrasts must be named (the name becomes the output `parameter` name) and may be
  given as pairwise `c(minuend, subtrahend)` character vectors or as general named numeric
  weight vectors over the group levels (e.g. `c(Placebo = -1, A = 0.5, B = 0.5)` for a
  pooled comparison); contrasts are evaluated in a contrast-coding-agnostic way. The
  `data.frame` produced by `as.data.frame()` / `pool()` now includes explicit
  `estimate_type`, `group`, `group_level_1`, `group_level_2`, `contrast_label` and `visit`
  columns when the analysis was performed with `ancova()`. The existing `parameter` column
  is retained for backwards compatibility. (#520)

## Bug Fixes

* `ancova()` now rejects interactions involving the treatment group in
  `vars$covariates`, avoiding treatment contrasts that depend on the reference
  values of interacting covariates. (#595)

# rbmi 1.6.1

## New Features
* rbmi now uses the `lifecycle` package 
* Added en-GB spell-check and a corresponding test to the package

## Documentation
* Documented the return value (`@return`) of all exported functions and marked
  internal helpers with `@keywords internal` (#567).
* Added executable `@examples` to the exported user-facing functions that were
  missing them, and marked the internal-only `has_class()`, `validate()` and
  `longDataConstructor` with `@keywords internal` (#570).

## Bug Fixes
* The vignette on retrieved dropout methods is now correctly embedded.
* Fixed numerous spelling errors and standardised nomenclature for missing not
  at random to `MNAR` (rather than a mix of `NMAR` and `MNAR`)
* Deprecated `nmar.rm` argument of `longdata$get_data` in favour of `mnar.rm` 
  for nomenclature consistency.
* Fixed a misleading error message in `imputation_list_single()` where a failure of
  the imputation-count-divisible-by-`D` check incorrectly reported that "multiple
  `ids` were detected" (#574)
* Improved CI/CD scripts to reliably fail GitHub CI/CD in case of failing tests.
* Fixed error message for `mu$visit` in `simulate_test_data()` to refer to 
  `visit` instead of `trt` (#578)
* Fixed a bug where each non-ignorable Stan warning from the Bayesian sampler
  was reported multiple times instead of once. (#572)
* Fixed the error message in `apply_delta()` to correctly refer to `data`
  instead of `dat` (#576)
* Fixed the broken GitHub badge in `README.md` (#548)


## Miscellaneous
* Replaced deprecated `structure()` special name `.Dim` with `dim` in unit tests
  to resolve an `R CMD check` NOTE (#581)
* Updated Marcel Wolbers' e-mail address (#583)

# rbmi 1.6.0

* Stan programs are constructed in memory and respect the cache setting
* Cache default directory location updated to be the local session (e.g. default cache won't persist across R sessions)
* Bug fixes to caching hash to better detect when cache is stale
* Rework of unit tests to have multiple tiers of tests which run under different scenarios
* Illustrate how to set Stan seed in `control_bayes()` in the quickstart vignette

# rbmi 1.5.2

## Bug Fixes

* Disable caching in tests on CRAN and reduce tests run on CRAN to conform to 10-minute limit

# rbmi 1.5.1

## Bug Fixes

* Modify caching in tests to speed up testing on CRAN.

# rbmi 1.5.0

## New Features

* All covariance structures are now also supported for Bayesian multiple imputation: `method_bayes()` gained additional `covariance` and `prior_cov` arguments to allow users to specify the covariance structure and prior for the Bayesian imputation model. Please see the updated statistical specifications vignette for details. (#501, #518)
* New function `mcse()` to calculate the Monte Carlo standard error for pooled estimates from (approximate) Bayesian imputation. (#493)

## Bug Fixes

* Fixed cluster used in parallel test and make sure tests clean up Stan files properly. (#523)
* Small updates and fixes to documentation. (#504, #506, #498)

# rbmi 1.4.1

## Bug Fixes

* Fixed Stan related bug that caused unit tests to fail on machines compiling with the C23 standard (#481)
* Fixed bug in unit test that caused false-positive reproducibility errors (#483)

# rbmi 1.4.0

## Breaking Changes

* Deprecated the `burn_in` and `burn_between` arguments in `method_bayes()` in favour of using the `warmup` and `thin` arguments, respectively, in the new `control` list produced by `control_bayes`. This is to align with the `rstan` package. (#477)

## New Features

* Added `control_bayes()` function to allow expert users to specify additional control arguments for the MCMC computations using `rstan`. (#477)

## Bug Fixes

* Fixed bug where `lsmeans(.weights = "proportional_em")` would error if there was only a single categorical variable in the dataset. (#412)
* Removed native pipes `|>` and lambda functions `\(x)` from code base to ensure package is backwards compatible with older versions of R. (#474)

# rbmi 1.3.1

* Fixed bug where stale caches of the `rstan` model were not being correctly cleared (#459)

# rbmi 1.3.0

## Breaking Changes

* Convert `rstan` to be a suggested package to simplify the installation process. This means that the Bayesian imputation functionality will not be available by default. To use this feature, you will need to install `rstan` separately (#441)
* Deprecated the `seed` argument to `method_bayes()` in favour of using the base `set.seed()` function (#431)

## New Features

* Added vignette on how to implement retrieved dropout models with time-varying intercurrent event (ICE) indicators (#414)
* Added vignette on how to obtain frequentist and information-anchored inference with conditional mean imputation using `rbmi` (#406)
* Added FAQ vignette including a statement on validation (#407 #440)
* Updates to `lsmeans()` for better consistency with the `emmeans` package (#412)
    * Renamed `lsmeans(..., weights = "proportional")` to `lsmeans(..., weights = "counterfactual")`to more accurately reflect the weights used in the calculation.
    * Added `lsmeans(..., weights = "proportional_em")` which provides consistent results with `emmeans(..., weights = "proportional")`
    * `lsmeans(..., weights = "proportional")` has been left in the package for backwards compatibility and is an alias for `lsmeans(..., weights = "counterfactual")` but now gives
    a message prompting users to use either "proportional_em" or "counterfactual" instead.
* Added support for parallel processing in the `analyse()` function (#370)
* Added documentation clarifying potential false-positive warnings from `rstan` (#288)
* Added support for all covariance structures supported by the `mmrm` package (#437)
* Updated `rbmi` citation detail (#423 #425)

## Miscellaneous Bug Fixes

* Stopped warning messages being accidentally suppressed when changing the ICE type in `impute()` (#408)
* Fixed equations not rendering properly in the `pkgdown` website (#433) 

# rbmi 1.2.6

* Updated unit tests to fix false-positive error on CRAN testing servers

# rbmi 1.2.5

* Updated internal Stan code to ensure future compatibility (@andrjohns, #390)
* Updated package description to include relevant references (#393)
* Fixed documentation typos (#393)

# rbmi 1.2.3

* Minor internal tweaks to ensure compatibility with the packages `rbmi` depends on

# rbmi 1.2.1

* Removed native pipes `|>` in testing code so package is backwards compatible with older servers
* Replaced our `glmmTMB` dependency with the `mmrm` package. This has resulted in the package being more stable (less model fitting convergence issues) as well as speeding up run times 3-fold. 

# rbmi 1.1.4

* Updated URLs for references in vignettes
* Fixed a bug where visit factor levels were re-constructed incorrectly in `delta_template()`
* Fixed a bug where the wrong visit was displayed in the error message for when a specific visit doesn't have any data in `draws()`
* Fixed a bug where the wrong input parameter was displayed in an error message in `simulate_data()`
  
# rbmi 1.1.1 & 1.1.3
 
* No change in functionality from 1.1.0
* Various minor tweaks to address CRAN checks messages
  
# rbmi 1.1.0
  
* Initial public release
