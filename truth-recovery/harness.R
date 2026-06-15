# truth-recovery/harness.R
# ----------------------------------------------------------------------------
# Wires the REPO'S OWN 3-level MA + RVE engine to a known-truth DGP and measures:
#   (1) whether the engine as-shipped (verbatim) fits at all on this metafor
#   (2) coverage of the true mu by the CR2 robust (RVE) CI vs the naive
#       model-based CI, under a 3-level structure with real clustering
#   (3) bias of the between-cluster / between-study variance estimates
#
# Honest reporting: numbers are whatever is measured. No tuning to a target.
# ----------------------------------------------------------------------------

here <- (function() {
  a <- commandArgs(FALSE)
  m <- grep("^--file=", a, value = TRUE)
  if (length(m)) dirname(normalizePath(sub("^--file=", "", m[1]))) else getwd()
})()
Sys.setenv(TR_REPO_R = normalizePath(file.path(here, "..", "R"), mustWork = FALSE))

source(file.path(here, "engine.R"))
source(file.path(here, "dgp-3level.R"))

run_coverage <- function(n_rep = 500,
                         mu = 0.30,
                         tau_cluster = 0.25,
                         tau_study = 0.15,
                         K = 20,
                         studies_per_cluster = 4,
                         base_seed = 7000,
                         verbose = FALSE) {

  verbatim_ok <- 0L
  legacy_ok <- 0L
  fixed_ok <- 0L
  rve_cover <- logical(0)
  naive_cover <- logical(0)
  sig_cluster <- numeric(0)
  sig_study   <- numeric(0)

  for (r in seq_len(n_rep)) {
    df <- simulate_3level(mu = mu, tau_cluster = tau_cluster,
                          tau_study = tau_study, K = K,
                          studies_per_cluster = studies_per_cluster,
                          seed = base_seed + r)

    # (1) verbatim repo engine (now = current fixed production)
    v <- engine_fit_verbatim(df)
    if (isTRUE(v$cr2$success)) verbatim_ok <- verbatim_ok + 1L

    # (1b) frozen pre-fix buggy formula = the "before" baseline (should be 0 on 5.x)
    if (isTRUE(engine_fit_legacy(df)$success)) legacy_ok <- legacy_ok + 1L

    # (2)/(3) fixed engine: coverage + variance recovery
    f <- engine_fit_fixed(df)
    if (isTRUE(f$success)) {
      fixed_ok <- fixed_ok + 1L
      rve_cover   <- c(rve_cover,   mu >= f$rve_ci_lb   && mu <= f$rve_ci_ub)
      naive_cover <- c(naive_cover, mu >= f$naive_ci_lb && mu <= f$naive_ci_ub)
      sig_cluster <- c(sig_cluster, f$sigma2_cluster)
      sig_study   <- c(sig_study,   f$sigma2_study)
    }
    if (verbose && r %% 100 == 0) cat("rep", r, "\n")
  }

  list(
    n_rep = n_rep,
    truth = list(mu = mu, tau2_cluster = tau_cluster^2, tau2_study = tau_study^2, K = K),
    verbatim_success_rate = verbatim_ok / n_rep,
    legacy_success_rate   = legacy_ok / n_rep,
    fixed_success_rate    = fixed_ok / n_rep,
    n_fixed = fixed_ok,
    rve_coverage   = mean(rve_cover),
    naive_coverage = mean(naive_cover),
    mean_sigma2_cluster = mean(sig_cluster),
    mean_sigma2_study   = mean(sig_study),
    bias_sigma2_cluster = mean(sig_cluster) - tau_cluster^2,
    bias_sigma2_study   = mean(sig_study)   - tau_study^2
  )
}

print_res <- function(tag, res) {
  cat(sprintf("\n----- %s (K=%d, %d reps) -----\n", tag, res$truth$K, res$n_rep))
  cat(sprintf("True mu=%.3f  tau2_cluster=%.4f  tau2_study=%.4f\n",
              res$truth$mu, res$truth$tau2_cluster, res$truth$tau2_study))
  cat(sprintf("Verbatim engine success rate : %.3f\n", res$verbatim_success_rate))
  cat(sprintf("Fixed engine success rate    : %.3f\n", res$fixed_success_rate))
  cat(sprintf("RVE-CR2 coverage of true mu  : %.3f  (nominal 0.95)\n", res$rve_coverage))
  cat(sprintf("Naive model-based coverage   : %.3f  (nominal 0.95)\n", res$naive_coverage))
  cat(sprintf("mean sigma2_cluster=%.4f (bias %+.4f)\n",
              res$mean_sigma2_cluster, res$bias_sigma2_cluster))
  cat(sprintf("mean sigma2_study  =%.4f (bias %+.4f)\n",
              res$mean_sigma2_study, res$bias_sigma2_study))
}

if (!exists("TR_HARNESS_NO_MAIN")) {
  cat("===== MLMResearch 3-level RVE truth-recovery =====\n")
  resB <- run_coverage(n_rep = 500, K = 20, base_seed = 7000)
  print_res("Scenario A: K=20 clusters", resB)
  resS <- run_coverage(n_rep = 500, K = 10, base_seed = 8000)
  print_res("Scenario B: K=10 clusters (small-sample)", resS)
}
