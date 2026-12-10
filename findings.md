# rbmi performance review: critical path

All numbers below come from runs on this machine (8 cores, R 4.6.2, mmrm 0.3.19, rstan, everything single core). Every recommendation was prototyped and timed against the current code, and its numerical output was compared with the current output. The benchmark and prototype scripts are in `./findings_bench/` (run them from the repo root so `.Rprofile`/`rv` loads; `setup.R` defines the data generator).

**Benchmark data:** `simulate_data()` with 6 post-baseline visits, about 20% missing, and JR strategy ICEs. The imputation model is `outcome_bl*visit + group*visit + sex + region + age` (22 fixed effects, unstructured covariance). The ANCOVA uses `outcome_bl + sex + region + age`. Sample sizes are N = 200 / 1000 / 3000 subjects.

---

## 1. Where the time goes today

### End-to-end, N = 1000 subjects, 100 samples (`findings_bench/e2e.R 500 100`)

| method | draws | impute | analyse | analyse + delta | pool |
|---|---|---|---|---|---|
| condmean bootstrap (B=100) | **52.7 s** | 3.4 s | 3.5 s | 4.7 s | 0.03 s |
| approxbayes (M=100) | **55.1 s** | 3.8 s | 3.3 s | 4.0 s | 0.04 s |
| bmlmi (B=25, D=4) | **14.6 s** | 3.0 s | 3.4 s | 4.5 s | 0.03 s |
| condmean jackknife (N=200 only) | **28.5 s** (200 fits) | 0.9 s | 3.4 s | 3.9 s | 0.05 s |

### Bayes, N = 1000 (`bayes2.R`)

| step | time |
|---|---|
| draws, M=200 | 45 s, of which **~33 s is Stan recompilation on every call** (see 2.1) |
| draws, M=1000 | 72 s (about 40 s sampling, about 30 s recompile) |
| impute, M=1000 | **43 s** |
| analyse, M=1000 | **33 s** per call (x number of tipping-point deltas) |

### How time splits inside each step

- **`draws()` (MLE methods):** 98% is `mmrm::mmrm()`, and about 96% of that is compiled TMB code. For one fit at N=500 (`prof_tmb.R`):
  - **`TMB::MakeADFun` taping: ~116 ms.** This is paid on every fit, because the data are baked into the AD tape.
  - The L-BFGS-B optimisation itself: ~40 ms.
  - **First `tmb_object$he()` call (hessian taping, used only for `theta_vcov` / convergence checks): ~110 ms.**
  - rbmi's own work (`get_data`, `as_model_df`, `extract_params`): about 4 ms, negligible.
  - In other words, about 80% of each fit is overhead that rbmi doesn't need.
- **`analyse()`:** about 40 ms per imputed dataset at N=1000 when a delta is applied (`prof_an.R`):
  - `extract_imputed_df`: 6.4 ms, rising to **15–18 ms with a delta**, because `apply_delta()` uses `merge()` plus a re-sort.
  - `ancova`: **19–21 ms for 6 visits**, of which the actual `lm()` fits are about 3 ms. The rest is `model.frame`, `[.data.frame`, rebuilding lsmeans designs, `vcov()`, asserts and metadata data.frames.
  - `validate(imputations)`: **180 ms, run twice per `analyse()` call.** At M=50 that is 17% of `analyse()`.
- **`impute()`:** about 65 µs per (subject × sample), all in R-level per-subject/per-sample function calls. About 30% of that is `assert_that()` / `validate()` called inside the inner loop.
- **`delta_template()` / `get_delta_template()`:** builds `Reduce(rbind, <one data.frame per subject>)`, which is **O(N²)**. It takes 0.84 s at N=1000 and **5.4 s at N=3000**. This is usually rerun for every tipping-point scenario.
- **`pool()`:** negligible.

---

## 2. Recommendations, ranked by end-to-end impact

### 2.1 Cache the compiled Stan model in memory (Bayes). Trivial fix, ~30 s saved per `draws()` call

`get_stan_model()` → `compile_stan_model()` → `rstan::stan_model(file=…, auto_write=TRUE)` prints "recompiling to avoid crashing R session" and **recompiles on every `draws()` call, even within the same session**. I measured this under `pkgload::load_all()` and have not checked it with an installed package. Each recompile costs about 30 s of compiler time; `user` time was 13 s against 45 s elapsed.

**Verified (`bayes3.R`):** wrapping `get_stan_model()` in a package-level environment keyed on `(covariance, prior_cov)` brings draws from **46 s down to 11.2 s** on second and later calls. That is 4x, and it applies once per endpoint/subgroup.

About 5 lines of R; I'd do this first.

Side note: with the same `set.seed(1)`, the first (compiling) call returned a different `beta[1]` from the later calls (9.66 vs 9.90). The seed-restore logic in `compile_stan_model()` doesn't seem to fully isolate the compile path from the RNG, so this is worth a separate look (issue #469 territory).

### 2.2 Replace `mmrm::mmrm()` with a sufficient-statistics REML for `"us"` covariance (bootstrap / approxbayes / bmlmi / jackknife). 4.6–9x faster draws, pure R

The unstructured MMRM (the default and most common choice) has a closed-form profiled REML/ML that depends on the data only through per-missingness-pattern cross-products (`X_j'X_l`, `X_j'y_l`, `y_j'y_l` for each visit pair). Once those are computed (about 2–7 ms, O(N)), each objective and gradient evaluation is O(#patterns · k² · p²) and **independent of N**. There's no AD taping and no Hessian.

The prototype is in `findings_bench/fast_us.R` and is about 120 lines of R:

- log-Cholesky parametrisation, so Σ is positive definite by construction;
- analytic gradient, checked against finite differences;
- `optim(BFGS)`;
- REML and ML.

Measured results (`test_fast_us.R`, `e2e_proto.R`):

| | mmrm per fit | prototype per fit | speedup |
|---|---|---|---|
| N=200, REML | 125–150 ms | 33 ms | 3.7–4.5x |
| N=1000, REML | 554 ms | 77 ms | **7.2x** |
| N=1000, ML | 543 ms | 60 ms | **9.1x** |
| **Full `draws()` condmean bootstrap B=100, N=1000** | **52.6 s** | **11.4 s** | **4.6x** |

Accuracy checks:

- At the optimum, beta and Σ agree with mmrm to about 1e-3 (relative Σ error < 1e-3).
- **The prototype reaches a lower (better) objective than mmrm in every one of the 7 datasets tested**, so the differences come from mmrm's stopping tolerance, not from errors in the prototype.
- The pooled `trt_6` estimate and CI matched to 5 significant figures (-1.84387 vs -1.84388; CI identical to 1e-5).

Notes for productionising:

- **Scope.** Use it for `cov_struct = "us"`, for both `same_cov = TRUE` and FALSE (FALSE is just one Σ per group, with patterns split by group). Keep mmrm for the other structures.
- **Speed scales with N.** The speedup grows with N because mmrm's taping cost is linear in N while this is not.
- **Convergence.** Map "failed" to `optim$convergence != 0`, a non-finite objective, or a non-PD Hessian (`optimHess` on the analytic gradient is about 20 ms if you want to keep that check).
- **Jackknife (extra win, not measured).** The leave-one-out sufficient statistics are the full-data statistics minus one subject's contribution, and the full-data θ is an excellent warm start. Each of the N fits would then cost only the optimiser, a few ms.
- **Optional C++ step.** Porting `us_obj` to C++/RcppEigen (about 150 lines) would cut the remaining ~60–80 ms further, roughly 3–5x on that part. It isn't needed to get the big win; do it only if you want draws to be close to free.
- **Reproducibility.** Estimates move at the 1e-4 level compared with mmrm, so snapshot/reproducibility tests will need tolerance updates.

#### Robustness stress test: error rates (`findings_bench/stress.R`)

Background: rbmi previously used `nlme::lme` and then `glmmTMB`. Both had high rates of failed or unresolvable fits during bootstrap sampling, and the fallback code didn't fully cover them. The risk of moving off mmrm is bringing that back, or worse, getting silently wrong fits.

**Error rates without validity checks** (the bare prototype, failure = optimiser didn't converge or threw an error):

| scenario | mmrm failure rate | bare prototype failure rate | bare prototype "succeeded" where mmrm failed |
|---|---|---|---|
| 30/arm, 32% missing, 200 boots | 17/200 (8.5%) | 0/200 (0%) | 17, i.e. degenerate fits reported as successes |
| 20/arm, 42% missing, 200 boots | 200/200 (100%) | 56/200 (28%) | 144, i.e. degenerate fits reported as successes |
| 50/arm, 45% missing, 200 boots | 57/200 (28.5%) | 3/200 (1.5%) | about 54 |
| 100/arm, 52% missing, 100 boots | 2/100 (2%) | 1/100 (1%) | about 1 |

A *lower* failure rate here is bad news. On data that can't be fitted, the bare optimiser returns a near-singular Σ (minimum eigenvalue around 5e-10) and reports convergence, instead of failing. The prototype also errors on rank-deficient bootstrap design matrices (a hard `chol()` error), so it needs a `tryCatch` too.

**Error rates with validity checks** (the table below):

Hard bootstrap settings: small n, 32–52% missing, a near-singular true Σ (visit correlations around 0.99), and 22 fixed effects plus 21 covariance parameters. mmrm here means rbmi's own `fit_mmrm()`, including its fallback optimisers. "Flagged" means the prototype plus a validity check: Σ condition number below 1e8, and a positive-definite Hessian from `optimHess` on the analytic gradient.

| scenario | mmrm failed | prototype flagged | flagged, mmrm ok | mmrm failed, prototype passed | passed checks but worse fit than mmrm |
|---|---|---|---|---|---|
| 30/arm, 32% missing, 200 boots | 17 | 17 | 1 | 1 | **1** (objective worse by 2.3) |
| 20/arm, 42% missing, 200 boots | 200 (not identifiable) | 200 | 0 | 0 | 0 |
| 50/arm, 45% missing, 200 boots | 57 | 56 | 2 | 3 | 0 |
| 100/arm, 52% missing, 100 boots | 2 | 3 | 1 | 0 | 0 |

What this shows:

- **The checks are essential.** Without them, the bare optimiser "converges" on data that can't be fitted (Σ minimum eigenvalue around 5e-10) and returns degenerate parameters without complaint.
- **With the checks, its failure detection is close to mmrm's.** Of the 4 cases where mmrm failed but the prototype passed, I didn't check whether those fits are trustworthy.
- **There is one undetected bad fit** (1 of 183): the prototype stopped at a clearly worse point and still passed the checks. This needs a cheap restart/polish step before shipping.

**Recommended design if adopted:** use the fast fit first; if it fails the checks, fall back to `mmrm::mmrm()`. That keeps the failure rate at or below mmrm's, and the speed win is kept because flagged samples are rare.

### 2.3 If keeping mmrm (non-`us` structures): skip the theta Hessian. ~25–30% faster fits

`mmrm::mmrm()` always computes `solve(tmb_object$he(theta))` (about 110 ms, mostly hessian taping), only for its convergence check. rbmi never uses `theta_vcov`.

Prototype (`proto_mmrm.R`): call `mmrm::fit_mmrm()` with `mmrm_control(disable_theta_vcov = TRUE, optimizer = "L-BFGS-B")`, then do your own PD check with `stats::optimHess(theta, fn, gr)` on the TMB gradient (20–47 ms). Results:

- N=200: 128 → 95 ms per fit.
- N=1000: 282 → 208 ms per fit.
- Identical beta and Σ when no warm start is used.

If you drop the PD check entirely (relying on optimiser convergence plus finite estimates), the fit is about 160 ms, roughly 43% faster.

You need to reimplement mmrm's fallback-optimiser loop yourself, because `nlminb` is disallowed with `disable_theta_vcov`.

I also tested warm-starting bootstrap fits from the original-data θ. It only gained about 4–15% and perturbs results at the 1e-3 level, so I don't recommend it.

### 2.4 `analyse()`: lean extract + lean ANCOVA. 5.6x faster, identical results (critical for tipping points)

Prototype in `proto_an.R`. The results matched `analyse()` to **1.4e-14** for both approxbayes and bootstrap imputations.

| piece (N=1000, per dataset) | current | lean | change |
|---|---|---|---|
| `extract_imputed_df` (no delta) | 6.4 ms | 1.9 ms | Vectorised `get_data`: one `unlist` of values, `y[miss] <- vals` on the vector instead of `new_data[is_miss, outcome] <- values` on the data.frame, `rep(new_ids, lengths)` instead of `mapply(paste0…)`. |
| `extract_imputed_df` (delta) | 14.9–17.7 ms | 2.9–3.3 ms | `apply_delta`: replace `merge()` + `order()` with `match()` on a `subjid\rvisit` key. A delta key that matches more than one row can still be detected with `anyDuplicated(key_d)`. |
| `ancova` (6 visits) | 19.2 ms | 4.0 ms | One `model.frame`/`model.matrix` per visit, then `qr()`; beta, residual variance and `(X'X)^-1` come from the QR. The counterfactual lsmeans design is `colMeans(X)` with the group columns set to each level's coding, which is valid because group interactions are already rejected. Contrasts are differences of those vectors. No `lm` object, `summary.lm`, `vcov()`, `do.call(lsmeans)` or per-visit metadata data.frames. Metadata is built once, not per dataset. |
| **Full `analyse(delta=)`, M=50** | **2.07 s / 2.24 s** | **0.36 s / 0.40 s** | **5.6x** |

**Also fix the double validation.** `analyse()` calls `validate(imputations)`, which already validates every `imputation_df`, and then `lapply(imputations$imputations, validate)` again. Each pass is about 180 ms at M=50 and N=1000, so the duplicate pass is about 17% of current `analyse()` time. It's also worth vectorising `validate.imputation_df`: one `vapply` over `class(x)[1]`, then `is.character(unlist(ids))` and `lengths()`, instead of a closure per subject.

Keep the general `ancova()` path for `weights != "counterfactual"` and use the lean path for the default.

### 2.5 `analyse()`: batched ANCOVA across imputations. 32x, for tipping points and Bayes/approxbayes

The ANCOVA estimates are linear in Y, and the design matrix doesn't depend on the imputed outcome.

- For **bayes/approxbayes**, every imputed dataset has the same subjects and covariates.
- For **any method in a tipping-point sweep**, each dataset's covariates are fixed across delta values.

So the whole analysis is one QR per visit plus a matrix solve: `B = qr.coef(qr, Y)` with Y of size n × M (or n × M × n_delta). Then `s² = colSums(qr.resid(qr, Y)²) / rdf`, and est/se are vector products with the lsmeans and contrast vectors.

**Verified (`proto_an.R approx`):** all M=50 analyses take **0.064 s, against 2.07 s currently (32x)**, with zero difference in estimates and se differences of 3e-17.

At the Bayes M=1000 scale, `analyse()` would go from 33 s to about 1.3 s per delta. A 20-point tipping grid would go from **about 11 minutes to under 30 s**.

This needs an internal fast path, for example when `identical(fun, ancova)` and the method is bayes/approxbayes, or a dedicated `analyse()` mode that takes a list of deltas. User-supplied `fun`s keep the current per-dataset loop. I recommend this as the second phase after 2.4.

### 2.6 `impute()`: drop inner-loop validation (30%), then vectorise by missingness pattern (large)

- **Quick win, verified (`proto_imp.R`).** Remove `validate()` / `assert_that()` from `impute_outcome`, `imputation_list_single` and `validate.imputation_list_single` inside the per-subject loop; the outer `validate(x)` still runs. `impute()` goes from **2.29 s to 1.57 s** (M=50, N=1000) and produces **bit-identical imputations** under the same seed.
- **Structural win.** For the built-in strategies, the imputation covariance (`compute_sigma`) and the conditional regression matrix `Σ12 Σ22⁻¹` depend only on (group, reference, `is_mar` pattern, missingness pattern, sample), not on the subject. Grouping subjects by pattern lets you do one `solve`/`chol` per (pattern, sample) and compute every subject's conditional mean/draw as a matrix product.
  - Micro-benchmark (`micro_imp.R`): **65 µs → 1.2 µs per subject-sample** (about 50x on the core math, with 15 subjects per pattern).
  - At Bayes M=1000, N=1000 this would bring `impute()` from **43 s to a few seconds**.
  - Custom user strategies (arbitrary R functions taking a per-subject `mu`) would keep the current path. Built-ins can be detected by identity against `getStrategies()` defaults.
  - C++ isn't needed; the vectorised R is already in the BLAS-bound regime.

### 2.7 `delta_template()`: vectorise `get_delta_template()`. O(N²) → O(N)

`Reduce(rbind, per-subject data.frames)` is quadratic. A vectorised build with `rep(ids, each = n_visits)` and the `unlist`-ed `is_mar` / `is_missing` / `is_post_ice` / strategy vectors (`dt2.R`) gives an identical data.frame (checked with `all.equal`):

- N=3000: **5.05 s → 0.009 s**.
- N=1000: about 0.84 s → negligible.

This is paid once per tipping-point scenario.

Similarly, `longDataConstructor$initialize()` calls `add_subject()` per subject, and each call does `which(ids == id)`, which is O(N²). It takes 0.27 s at N=1000 and 1.24 s at N=3000. Using `split(seq_len(nrow), subjid)` once would remove it. This is a smaller win, paid once per `draws()`.

---

## 3. C/C++ assessment

| candidate | verdict |
|---|---|
| MMRM likelihood (draws) | Already C++ via TMB. **The cost is TMB per-fit taping and Hessian, not arithmetic.** A pure-R sufficient-statistics rewrite (2.2) beats it 5–9x, so C++ isn't needed for the big win. Optional: port `us_obj` (about 150 lines of RcppEigen) for a further ~3–5x on that part. |
| ANCOVA / analyse | Not worth it. The cost is R object overhead; lean R (5.6x) or batched linear algebra (32x) solves it. |
| impute inner loop | Not needed. Pattern-vectorised R gives about 50x on the core math. C++ would only matter if you insisted on per-subject custom strategies, which can't go to C++ anyway. |
| Stan model (Bayes) | The likelihood is already grouped by missingness pattern. A sufficient-statistics reformulation only helps when N ≫ #patterns·p, and wasn't worth it at N=1000 by my operation count. The real Bayes cost is the recompilation (2.1) plus impute/analyse at large M (2.5, 2.6). |

Overall, none of the large wins need C++.

---

## 4. Projected impact, from the measured per-component speedups

**N=1000, condmean bootstrap B=100, plus a 20-point tipping-point sweep with a delta template per point:**

| step | current | after 2.2, 2.4, 2.6 (quick), 2.7 |
|---|---|---|
| draws | 53 s | ~11 s |
| impute | 3.4 s | ~2.4 s |
| 20 × (delta_template + analyse) | 20 × (0.84 + 4.7) ≈ 111 s | 20 × (~0.01 + ~0.8) ≈ 16 s |
| **total** | **~167 s** | **~30 s (≈5.5x)** |

**N=1000, Bayes M=1000, 20-point tipping sweep:**

| step | current | after the fixes |
|---|---|---|
| draws | 72 s, of which ~30 s is recompile | ~40 s (2.1) |
| impute | 43 s | ~3–5 s (2.6) |
| 20 × analyse | 20 × 33 s ≈ 660 s | ~20–30 s batched (2.5), or ~120 s lean only (2.4) |
| **total** | **~13 min** | **~1–3 min** |

## 5. Suggested order of work

1. **Memoise the Stan model (2.1).** About 5 lines.
2. **Fix `analyse()` validation and `delta_template()` (2.4 double-validate, 2.7).** About 30 lines; trivial risk, identical output.
3. **Lean extract + lean ANCOVA (2.4).** About 100 lines, identical output to 1e-14.
4. **Strip inner-loop asserts in `impute()` (2.6 quick win).** Bit-identical.
5. **Sufficient-statistics `"us"` MMRM (2.2), plus the mmrm `disable_theta_vcov` path for other structures (2.3).** This is the largest draws win; it needs test tolerance updates.
6. **Batched ANCOVA fast path (2.5) and pattern-vectorised `impute()` (2.6).** Larger refactors with the largest wins for Bayes and tipping points.
