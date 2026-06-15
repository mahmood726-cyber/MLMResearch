# truth-recovery/engine.R
# ----------------------------------------------------------------------------
# Loads the REPO'S OWN multilevel-MA / RVE engine VERBATIM from R/, then exposes
# two entry points used by the harness:
#
#   engine_fit_verbatim(df)  -> calls the repo's test_rve_cr2()/test_reml_basic()
#                               EXACTLY as written (no edits to R/ files).
#
#   engine_fit_fixed(df)     -> same 3-level rma.mv + clubSandwich CR2 RVE, but
#                               with the ONE documented bug-fix applied:
#                               the random-effects formula uses data=df + bare
#                               variable names instead of `$`/`[[ ]]` notation,
#                               which metafor >= 5.x rejects.
#
# The verbatim path is kept so the harness can DEMONSTRATE the bug (every fit
# returns success=FALSE on metafor 5.0.1). The fixed path lets us measure what
# coverage the intended method achieves once the formula bug is corrected.
#
# Nothing in R/ is modified. This file only sources and wraps it.
# ----------------------------------------------------------------------------

.libPaths("C:/Users/mahmo/Rlibs")
suppressMessages({ library(metafor); library(clubSandwich) })

`%||%` <- function(x, y) if (is.null(x)) y else x

# Resolve the repo's R/ directory. The harness sets TR_REPO_R before sourcing;
# otherwise fall back to a path search up from the working directory.
.tr_src <- Sys.getenv("TR_REPO_R", "")
if (!nzchar(.tr_src) || !dir.exists(.tr_src)) {
  for (cand in c("R", "../R", "../../R",
                 "C:/Projects/truth-recovery-sweep/MLMResearch/R")) {
    if (dir.exists(cand) && file.exists(file.path(cand, "test_framework.R"))) {
      .tr_src <- cand; break
    }
  }
}
stopifnot(dir.exists(.tr_src))

# --- Source the repo engine VERBATIM -----------------------------------------
source(file.path(.tr_src, "test_framework.R"))   # test_reml_basic, test_rve_cr2, test_rve_cr1
source(file.path(.tr_src, "adaptive_rve.R"))     # adaptive_rve, etc.

# --- Verbatim path: call the repo's engine exactly as shipped ----------------
# After the truth-recovery-fix, the shipped functions fit correctly; this path now
# reflects the CURRENT (fixed) production and should succeed.
engine_fit_verbatim <- function(df, cluster_var = "review_id") {
  reml <- test_reml_basic(df, cluster_var = cluster_var, silent = TRUE)
  cr2  <- test_rve_cr2(df, cluster_var = cluster_var, silent = TRUE)
  list(reml = reml, cr2 = cr2)
}

# --- Legacy path: the PRE-FIX buggy random-effects formula, frozen here -------
# Reproduces the original `random = list(~ 1 | df[[cluster_var]], ~ 1 | df$study_id)`
# call so the harness can still DEMONSTRATE the metafor >= 5.x failure (success
# rate 0.000) as the "before" baseline now that R/ carries the fix.
engine_fit_legacy <- function(df, cluster_var = "review_id") {
  V <- diag(df$seTE^2, nrow = nrow(df))
  fit <- tryCatch(
    metafor::rma.mv(
      yi = df$TE, V = V,
      random = list(~ 1 | df[[cluster_var]], ~ 1 | df$study_id),  # <- $/[[ ]] = bug
      method = "REML"
    ),
    error = function(e) NULL
  )
  list(success = !is.null(fit) && inherits(fit, "rma.mv"))
}

# --- Fixed path: identical model, ONE documented fix (data= instead of $) -----
# This mirrors test_reml_basic + test_rve_cr2 line-for-line in intent; the ONLY
# change is the random formula construction flagged as the bug.
engine_fit_fixed <- function(df, cluster_var = "review_id") {
  V <- diag(df$seTE^2, nrow = nrow(df))
  cl <- df[[cluster_var]]

  fit <- tryCatch(
    metafor::rma.mv(
      yi = TE, V = V, data = df,
      random = list(~ 1 | review_id, ~ 1 | study_id),   # <- data=df + bare names
      method = "REML"
    ),
    error = function(e) NULL
  )
  if (is.null(fit) || !inherits(fit, "rma.mv")) {
    return(list(success = FALSE))
  }

  # Naive (model-based) Wald CI for mu from rma.mv
  naive_ci_lb <- as.numeric(fit$ci.lb)
  naive_ci_ub <- as.numeric(fit$ci.ub)

  # CR2 robust variance clustered by review_id (as the repo intends)
  rob <- tryCatch({
    Vc <- clubSandwich::vcovCR(fit, cluster = cl, type = "CR2")
    ct <- clubSandwich::coef_test(fit, vcov = Vc, cluster = cl)
    # NOTE: this clubSandwich version's coef_test() returns SE + Satterthwaite
    # df (df_Satt) but NO CI.L/CI.U columns. The repo's test_rve_cr2() reads
    # coef_test$CI.L / $CI.U, which are therefore NULL -> the shipped engine
    # would report NA RVE intervals even after the formula bug is fixed.
    # We construct the CR2 RVE CI correctly here: est +/- t_{df_Satt} * SE.
    est  <- as.numeric(ct$beta)
    se   <- as.numeric(ct$SE)
    dfS  <- as.numeric(ct$df_Satt)
    tcrit <- stats::qt(0.975, df = dfS)
    list(ci_lb = est - tcrit * se, ci_ub = est + tcrit * se, se = se, df = dfS)
  }, error = function(e) NULL)

  out <- list(
    success = TRUE,
    mu_hat = as.numeric(fit$beta),
    naive_ci_lb = naive_ci_lb,
    naive_ci_ub = naive_ci_ub,
    # sigma2[1] = between-cluster (review) variance, sigma2[2] = between-study
    sigma2_cluster = as.numeric(fit$sigma2[1]),
    sigma2_study   = as.numeric(fit$sigma2[2])
  )
  if (!is.null(rob)) {
    out$rve_ci_lb <- as.numeric(rob$ci_lb)
    out$rve_ci_ub <- as.numeric(rob$ci_ub)
    out$rve_se    <- as.numeric(rob$se)
    out$rve_df    <- as.numeric(rob$df)
  } else {
    out$success <- FALSE
  }
  out
}
