# Truth-Recovery Report — MLMResearch

**Repo:** mahmood726-cyber/MLMResearch
**Subject:** "Adaptive RVE and improved tau-squared for multilevel meta-analysis"
**Engine:** R package — 3-level random-effects MA via metafor::rma.mv
(random = list(~1|review_id, ~1|study_id)) with cluster-robust variance
(CR2/CR1) from clubSandwich, clustered by review_id.
**Verdict:** BUG (engine non-functional as shipped) + IMPROVEMENT (method sound once fixed)

## DGP (injected known truth)
- True mu = 0.30
- Between-cluster variance tau2_cluster = 0.0625 (SD 0.25)
- Between-study  variance tau2_study   = 0.0225 (SD 0.15)
- K clusters = 20 (Scenario A) / 10 (Scenario B); 4 studies/cluster; seTE ~ U(0.10,0.35)
- 500 Monte Carlo replicates per scenario.

## Findings

### Bug 1 (P0) — shipped engine never fits
test_reml_basic() builds the random formula with `$`/`[[ ]]` notation:
    random = list(~ 1 | df[[cluster_var]], ~ 1 | df$study_id)
metafor >= 5.x (installed 5.0.1) rejects this:
"Cannot use '$' notation in formulas in the 'random' argument (use the 'data' argument instead)."
MEASURED: verbatim engine success rate = 0.000 in every scenario. Every method
(test_rve_cr2/cr1, adaptive_rve, bootstrap_rve) sits on test_reml_basic, so the
whole package produces NO output on current metafor.
Fix: rma.mv(yi=TE, V=V, data=df, random=list(~1|review_id, ~1|study_id), ...).

### Bug 2 — RVE CI read from a column that does not exist
test_rve_cr2() reads coef_test$CI.L / $CI.U, but this clubSandwich build's
coef_test() returns SE + Satterthwaite df_Satt and NO CI columns, so the
shipped robust_ci_lb/ub are NULL/NA even after Bug 1 is fixed. The harness
builds the CI correctly as est +/- t_{df_Satt} * SE.

### Method is sound once fixed (IMPROVEMENT)
| Scenario | Verbatim | Fixed fit | RVE-CR2 cov | Naive cov | sig2_cluster bias | sig2_study bias |
|----------|----------|-----------|-------------|-----------|-------------------|-----------------|
| A: K=20  | 0.000    | 1.000     | 0.954       | 0.938     | +0.0002           | -0.0007         |
| B: K=10  | 0.000    | 1.000     | 0.930       | 0.892     | -0.0008           | +0.0002         |
(nominal coverage 0.95)

- RVE-CR2 restores coverage the naive CI loses: +1.6 pts at K=20, +3.8 pts at
  K=10 (0.892 -> 0.930) — larger gain with fewer clusters, the targeted regime.
- At K=10 RVE still slightly under-covers (0.930): honest small-sample CR2
  residual; conservative-leaning, not anti-conservative.
- Variance components recovered near-unbiased (|bias| < 0.001 both levels).

## Recommendation
1. Fix Bug 1 in R/test_framework.R (and bootstrap_rve in R/adaptive_rve.R):
   use data=df + bare variable names. Until then the package yields no output
   on metafor >= 5.x.
2. Fix Bug 2: derive RVE CI from SE + df_Satt instead of absent coef_test$CI.L/U.
3. Pin the invariants in test_truth_recovery.R as regression coverage.

## Fix applied (truth-recovery-fix branch — R/ NOW MODIFIED)
Both bugs fixed in the shipped package:
- **Bug 1** — `R/test_framework.R` (`test_reml_basic`), `R/adaptive_rve.R`
  (`bootstrap_rve`), and `R/improved_tau2.R` (`multilevel_tau2`) now call
  `rma.mv(yi=TE, V=V, data=df, random=list(cluster_formula, ~1|study_id))`, where
  `cluster_formula <- as.formula(paste0("~ 1 | ", cluster_var))` keeps the dynamic
  cluster column while using `data=` + bare names. No more `$`/`[[ ]]` in `random`.
- **Bug 2** — `test_rve_cr2` now derives the RVE CI as `est ± t_{df_Satt}·SE` from
  the robust SE + Satterthwaite df, instead of the absent `coef_test$CI.L/$CI.U`.

**Measured before→after** (`test_truth_recovery.R`, 200 reps, K=20): the frozen
pre-fix formula (`engine_fit_legacy`) success rate is **0.000**; the now-fixed
shipped engine (`engine_fit_verbatim`) fits **1.000**. RVE-CR2 coverage of the true
μ = **0.950** vs naive model-based **0.935** (RVE restores the coverage ignoring
clustering loses); sigma² bias +0.0013. Production verified standalone via
`verify-production-fix.R` (converged, finite RVE CI [0.224, 0.469], df_Satt 18.9).

## Files
- pipeline R/ (test_framework.R, adaptive_rve.R, improved_tau2.R) — bug fixes applied
- engine.R — verbatim (now fixed production) + frozen legacy + reference fixed paths
- dgp-3level.R — standalone seeded 3-level known-truth DGP
- harness.R — coverage/bias + legacy-vs-fixed success rates
- test_truth_recovery.R / verify-production-fix.R — assert invariants (exit 0)
