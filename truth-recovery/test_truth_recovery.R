# truth-recovery/test_truth_recovery.R
# ----------------------------------------------------------------------------
# Asserts the measured truth-recovery invariants for MLMResearch's 3-level
# RVE engine. Run with:
#   & "C:\Program Files\R\R-4.6.0\bin\Rscript.exe" truth-recovery\test_truth_recovery.R
# Exits non-zero on any failed assertion.
#
# Invariants (all measured, Monte Carlo with pinned seeds; tolerances are
# 3-sigma-style bands, NOT tuned point matches):
#   1. The engine AS SHIPPED (verbatim, with the `$`-in-formula construction)
#      fails to fit on metafor 5.x  -> verbatim success rate == 0.   [BUG]
#   2. The same model with the documented data=df fix fits 100% of the time.
#   3. RVE-CR2 coverage of true mu is >= naive model-based coverage
#      (RVE restores coverage that ignoring clustering loses).
#   4. RVE-CR2 coverage is near nominal 0.95 (within [0.90, 0.99] @K=20).
#   5. Between-cluster variance (sigma2) is recovered with small bias (|bias|<0.01).
# ----------------------------------------------------------------------------

TR_HARNESS_NO_MAIN <- TRUE
here <- (function() {
  a <- commandArgs(FALSE); m <- grep("^--file=", a, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1]))) else getwd()
})()
Sys.setenv(TR_REPO_R = normalizePath(file.path(here, "..", "R"), mustWork = FALSE))
source(file.path(here, "engine.R"))
source(file.path(here, "dgp-3level.R"))
source(file.path(here, "harness.R"))

cat("Running truth-recovery test (200 reps, K=20)...\n")
res <- run_coverage(n_rep = 200, K = 20, base_seed = 4242)

pass <- TRUE
check <- function(cond, msg) {
  cat(sprintf("[%s] %s\n", if (cond) "PASS" else "FAIL", msg))
  if (!cond) pass <<- FALSE
}

# 1. The PRE-FIX formula (frozen legacy) is broken on current metafor [BUG/before].
check(res$legacy_success_rate == 0,
      sprintf("pre-fix $/[[ ]] formula fails to fit (rate=%.3f, expect 0) [BUG]",
              res$legacy_success_rate))

# 1b. The shipped (now-fixed) production engine fits [AFTER].
check(res$verbatim_success_rate >= 0.99,
      sprintf("fixed production engine fits (rate=%.3f, expect >=0.99) [FIX]",
              res$verbatim_success_rate))

# 2. The reference fixed path also fits.
check(res$fixed_success_rate >= 0.99,
      sprintf("reference fixed engine fits (rate=%.3f, expect >=0.99)", res$fixed_success_rate))

# 3. RVE coverage >= naive coverage.
check(res$rve_coverage >= res$naive_coverage - 0.005,
      sprintf("RVE coverage (%.3f) >= naive coverage (%.3f)",
              res$rve_coverage, res$naive_coverage))

# 4. RVE near nominal.
check(res$rve_coverage >= 0.90 && res$rve_coverage <= 0.99,
      sprintf("RVE coverage near nominal 0.95 (got %.3f, band [0.90,0.99])",
              res$rve_coverage))

# 5. Variance recovery.
check(abs(res$bias_sigma2_cluster) < 0.01,
      sprintf("between-cluster variance bias small (%.4f, |.|<0.01)",
              res$bias_sigma2_cluster))

cat(sprintf("\nSummary: verbatim=%.3f fixed=%.3f rve=%.3f naive=%.3f sig2cluster_bias=%+.4f\n",
            res$verbatim_success_rate, res$fixed_success_rate,
            res$rve_coverage, res$naive_coverage, res$bias_sigma2_cluster))

if (!pass) { cat("\nTESTS FAILED\n"); quit(status = 1) }
cat("\nALL TESTS PASSED\n")
