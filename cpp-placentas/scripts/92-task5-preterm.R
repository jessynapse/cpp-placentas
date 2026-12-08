# ==============================================================================
# 92-task5-preterm.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 5: preterm birth
#
# Uses the Task 3 primary imputation (87: cleaned gestational age, BMI,
# diabetes and chronic hypertension removed from the imputation model) and the primary
# 9-covariate model with the primary weights (ipw9).
#   Sensitivity C: restrict to term births (cleaned gestational age 37 weeks
#     or more). Infants with missing gestational age are excluded.
#   Sensitivity D: add gestational age to the outcome model, as categories
#     (<32, 32-33, 34-36, 37-38, 39-40, 41-44 weeks) so no linear form is
#     assumed. Infants with missing gestational age are excluded, so the
#     primary model is also refitted in the same infants for comparison.
# Gestational age may lie on the pathway from placental injury to IH, so
# C and D estimate something closer to a direct effect not through gestational
# age, and can be biased if gestational age and IH share unmeasured causes.
#
# Input:  data/rev3/primary/imputed_long.RDS (87)
# Output: revision-dec2026/task5_preterm.csv
# ==============================================================================

source(if (file.exists("scripts/88-revision-helpers-v2.R")) "scripts/88-revision-helpers-v2.R" else "88-revision-helpers-v2.R")
cache <- new_cache(file.path(in_dir, "rev_fits_rev3_primary.RDS"))
A <- load_rev3("primary")

ex <- lapply(A$ex, function(d) d %>% mutate(
  ga6 = factor(case_when(ga < 32 ~ "<32", ga < 34 ~ "32-33", ga < 37 ~ "34-36", ga < 39 ~ "37-38", ga < 41 ~ "39-40", TRUE ~ "41-44"),
               c("39-40", "<32", "32-33", "34-36", "37-38", "41-44"))))
term  <- lapply(ex, function(d) d[!is.na(d$ga) & d$ga >= 37, ])
ga_ok <- lapply(ex, function(d) d[!is.na(d$ga), ])
adj <- paste(c("joint", red9), collapse = " + ")
fits <- list(
  `Primary, all 40,700` = list(fit_pool_cached(cache, "joint_adj", adj, "ipw9", data = A$ex), A$ex),
  `Sensitivity C, term births only (37 weeks or more)` = list(fit_pool_cached(cache, "t4_term", adj, "ipw9", data = term), term),
  `Primary, infants with gestational age recorded` = list(fit_pool_cached(cache, "t4_ga_ok", adj, "ipw9", data = ga_ok), ga_ok),
  `Sensitivity D, + gestational age in the outcome model` = list(fit_pool_cached(cache, "t4_adj_ga", paste(adj, "+ ga6"), "ipw9", data = ga_ok), ga_ok))

d1 <- A$ex[[1]]
est <- imap_dfr(fits, function(f, m) tibble(model = m, exposure = names(jt),
  `aRR (95% CI)` = map_chr(jt, ~ fx(term_rr(f[[1]], .x))), aRR = map_dbl(jt, ~ term_rr(f[[1]], .x)[["rr"]]),
  n_cases = sum(f[[2]][[1]]$ih1), n_obs = nrow(f[[2]][[1]]))) %>%
  group_by(exposure) %>% mutate(pct_change_vs_primary = sprintf("%+.1f%%", 100 * (aRR / aRR[1] - 1))) %>% ungroup()
counts <- d1 %>% group_by(joint) %>% summarise(n = n(), ga_missing = sum(is.na(ga)), preterm = sum(ga < 37, na.rm = TRUE),
                                               term = sum(ga >= 37, na.rm = TRUE), cases_term = sum(ih1[!is.na(ga) & ga >= 37]), .groups = "drop")
print(est, n = Inf, width = Inf); print(counts)
out <- bind_rows(
  est %>% transmute(section = "Four-level aRR vs neither", model, item = exposure,
                    value = sprintf("%s, change vs primary (all 40,700) %s, %d cases / %s infants", `aRR (95% CI)`, pct_change_vs_primary, n_cases, fmt_n(n_obs))),
  counts %>% transmute(section = "Counts by pattern (cleaned gestational age)", model = "", item = as.character(joint),
                       value = sprintf("n %s, preterm %s, term %s (IH cases %d), gestational age missing %s",
                                       fmt_n(n), fmt_n(preterm), fmt_n(term), cases_term, fmt_n(ga_missing))))
write_csv(out, file.path(rev_dir, "task5_preterm.csv"))
cat("\nDone\n")
