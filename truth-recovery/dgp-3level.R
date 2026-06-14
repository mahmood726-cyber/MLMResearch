# truth-recovery/dgp-3level.R
# ----------------------------------------------------------------------------
# Standalone, seeded known-truth data-generating process for 3-level
# (multilevel) meta-analysis. Self-contained; depends on nothing in the repo.
#
# Hierarchy matching the engine's random = list(~1|review_id, ~1|study_id):
#   cluster c = 1..K          (review_id)   between-cluster SD = tau_cluster
#     study  s in cluster c   (study_id)    between-study   SD = tau_study
#       effect i in study     (analysis_id) sampling SE = seTE_i (known V)
#
# True model:
#   mu_c     = mu + N(0, tau_cluster^2)
#   theta_cs = mu_c + N(0, tau_study^2)
#   TE_csi   = theta_cs + N(0, seTE_csi^2)
#
# Returns a data.frame with columns the engine expects:
#   TE, seTE, review_id, study_id, analysis_id
# ----------------------------------------------------------------------------

simulate_3level <- function(mu = 0.30,
                            tau_cluster = 0.25,   # between-cluster (review) SD
                            tau_study   = 0.15,   # between-study SD within cluster
                            K = 20,               # number of clusters (review_id)
                            studies_per_cluster = 4,
                            effects_per_study = 1,
                            se_min = 0.10, se_max = 0.35,
                            seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  rows <- list()
  idx <- 0L
  for (c in seq_len(K)) {
    mu_c <- mu + rnorm(1, 0, tau_cluster)
    for (s in seq_len(studies_per_cluster)) {
      theta_cs <- mu_c + rnorm(1, 0, tau_study)
      study_id <- c * 1000L + s
      for (e in seq_len(effects_per_study)) {
        idx <- idx + 1L
        se  <- runif(1, se_min, se_max)
        te  <- theta_cs + rnorm(1, 0, se)
        rows[[idx]] <- data.frame(
          TE = te, seTE = se,
          review_id = c, study_id = study_id,
          analysis_id = study_id * 10L + e,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  out <- do.call(rbind, rows)
  attr(out, "truth") <- list(mu = mu, tau_cluster = tau_cluster,
                             tau_study = tau_study, K = K)
  out
}
