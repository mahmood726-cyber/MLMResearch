TR_HARNESS_NO_MAIN <- TRUE
here <- "C:/Projects/truth-recovery-sweep/MLMResearch/truth-recovery"
Sys.setenv(TR_REPO_R = "C:/Projects/truth-recovery-sweep/MLMResearch/R")
source(file.path(here, "engine.R"))
source(file.path(here, "dgp-3level.R"))
source(file.path(here, "harness.R"))
res <- run_coverage(n_rep = 30, base_seed = 9000, verbose = FALSE)
cat("verbatim_success_rate:", res$verbatim_success_rate, "\n")
cat("fixed_success_rate:", res$fixed_success_rate, "\n")
cat("rve_coverage:", res$rve_coverage, "\n")
cat("naive_coverage:", res$naive_coverage, "\n")
cat("mean_sigma2_cluster:", res$mean_sigma2_cluster, " truth:", 0.25^2, "\n")
