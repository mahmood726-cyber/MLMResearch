# Verifies the PRODUCTION test_framework.R / improved_tau2.R entry points now fit
# on metafor >= 5.x (the $/[[ ]] formula bug). Run: Rscript truth-recovery/verify-production-fix.R
suppressMessages({library(metafor); library(clubSandwich)})
this <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])
root <- file.path(dirname(this), "..")
source(file.path(root, "truth-recovery", "dgp-3level.R"))
source(file.path(root, "R", "test_framework.R"))
source(file.path(root, "R", "improved_tau2.R"))

set.seed(42)
df <- simulate_3level(mu = 0.30, K = 20, studies_per_cluster = 4, seed = 42)
cat("data cols:", paste(names(df), collapse = ","), " nrow:", nrow(df), "\n")

b <- test_reml_basic(df, "review_id", silent = TRUE)
cat("test_reml_basic convergence:", b$convergence, "\n")
if (!is.null(b$result$beta)) cat("  mu_hat:", round(as.numeric(b$result$beta), 4), "(true 0.30)\n")

r <- test_rve_cr2(df, "review_id", silent = TRUE)
cat("test_rve_cr2 success:", isTRUE(r$success), "\n")
ci_lb <- r$rve$robust_ci_lb; ci_ub <- r$rve$robust_ci_ub
if (isTRUE(r$success)) cat("  RVE-CR2 CI: [", round(ci_lb, 4), ",", round(ci_ub, 4), "] df_Satt:", round(r$rve$robust_df, 2), "\n")

t2 <- multilevel_tau2(df, "review_id")
cat("multilevel_tau2 sigma2_cluster:", round(t2$sigma2_cluster, 4), " sigma2_study:", round(t2$sigma2_study, 4), "(true 0.0625 / 0.0225)\n")

ok <- identical(b$convergence, "converged") && isTRUE(r$success) &&
      is.finite(ci_lb) && is.finite(ci_ub)
cat(if (ok) "\nPRODUCTION FIX VERIFIED: engine fits + RVE CI finite on metafor 5.x\n" else "\nFAIL: production still broken\n")
quit(status = if (ok) 0 else 1)
