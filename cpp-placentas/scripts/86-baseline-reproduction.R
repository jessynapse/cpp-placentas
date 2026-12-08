# ==============================================================================
# 86-baseline-reproduction.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision: confirm the current pipeline reproduces the
# primary estimate before anything is changed.
#
# 07 (cohort) -> 49 (imputation) -> 50 (weights), all run unchanged in this
# session, then the primary model as 71 to 73: 9 covariates, stabilised IPCW
# re-estimated from both placental patterns plus the 9 covariates, modified
# Poisson GEE, exchangeable, clustered on MOMID, Rubin's rules.
# Target: both patterns aRR 1.36 (1.04, 1.77).
#
# Input:  data/weighted_long_m50y.RDS
# Output: revision-dec2026/baseline_reproduction.csv
# ==============================================================================

source(if (file.exists("scripts/77-revision-helpers.R")) "scripts/77-revision-helpers.R" else "77-revision-helpers.R")
cache <- new_cache(file.path(in_dir, "rev_fits_86_baseline.RDS"))
B <- load_imp(file.path(in_dir, "weighted_long_m50y.RDS"))
f <- fit_pool_cached(cache, "joint_adj", paste(c("joint", red9), collapse = " + "), "ipw9", data = B$ex)
target <- c(`Maternal vascular malperfusion only` = "1.09 (0.90, 1.32)", `Acute inflammation only` = "1.05 (0.85, 1.30)",
            Both = "1.36 (1.04, 1.77)")
out <- tibble(exposure = names(jt), reproduced = map_chr(jt, ~ fx(term_rr(f, .x))), manuscript_v6.6 = unname(target[names(jt)])) %>%
  mutate(match = reproduced == manuscript_v6.6, n_cases = f$n_cases, n_obs = f$n_obs, n_imps = f$n_imps)
print(out, width = Inf)
write_csv(out, file.path(rev_dir, "baseline_reproduction.csv"))
if (!all(out$match)) stop("The current pipeline does NOT reproduce the manuscript estimates.")
cat("Baseline reproduced.\n")
