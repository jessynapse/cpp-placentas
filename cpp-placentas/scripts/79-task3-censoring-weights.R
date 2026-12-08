# ==============================================================================
# 79-task3-censoring-weights.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 3: censoring weights
#
# Uses the cleaned-gestational-age rerun (78, data/clean). Primary weights
# (ipw9): stabilised, within each imputation on all 45,268, denominator =
# both placental patterns + 9 covariates, numerator = intercept only.
#   Summary: mean, minimum, 1st and 99th percentiles, maximum, stacked over
#   the 50 imputations, among the 40,700 examined (the weights used) and all.
#   Sensitivity A: denominator also includes gestational age (cleaned, 75 rule)
#     and birthweight, as categories with a missing category so no infant is
#     dropped: gestational age <32, 32-36, 37-41, 42-44 weeks, missing;
#     birthweight <1,500, 1,500-2,499, 2,500-3,999, >=4,000 g, missing.
#     Outcome model unchanged.
#   Sensitivity B: target population = live births (729 foetal deaths
#     dropped). Weight = w1 x w2, each stabilised with an intercept-only
#     numerator and a denominator of both patterns + 9 covariates:
#     w1 survival to 12 months among live births, w2 examination among
#     survivors.
# Four-level aRRs (9-covariate outcome model) under each.
#
# Input:  data/clean/weighted_long_m50y.RDS
# Output: revision-dec2026/task3_censoring_weights.csv
# ==============================================================================

source(if (file.exists("scripts/77-revision-helpers.R")) "scripts/77-revision-helpers.R" else "77-revision-helpers.R")
cache <- new_cache(file.path(in_dir, "rev_fits_78_after.RDS"))   # shared with 78: same data, primary fit reused
A <- load_imp(file.path(in_dir, "clean", "weighted_long_m50y.RDS"))

addw <- function(d) {
  d <- d %>% mutate(
    ga_cat = factor(case_when(is.na(ga) ~ "Missing", ga < 32 ~ "<32", ga < 37 ~ "32-36", ga < 42 ~ "37-41", TRUE ~ "42-44"),
                    c("37-41", "<32", "32-36", "42-44", "Missing")),
    bw_cat = factor(case_when(is.na(bw) ~ "Missing", bw < 1500 ~ "<1500", bw < 2500 ~ "1500-2499", bw < 4000 ~ "2500-3999", TRUE ~ ">=4000"),
                    c("2500-3999", "<1500", "1500-2499", ">=4000", "Missing")),
    surv = as.integer(exclusion == 0))
  d$ipwA <- rw(d, c(red9, "ga_cat", "bw_cat"))
  w1 <- rw(d, red9, outcome = "surv", rows = d$foetal == 0)
  w2 <- rw(d, red9, outcome = "ih_obs", rows = d$exclusion == 0)
  d$ipwB <- w1 * w2
  d
}
all2 <- lapply(A$all, addw)
ex2 <- lapply(all2, function(d) d %>% filter(!is.na(ih1), exclusion == 0) %>% arrange(MOMID))
stopifnot(nrow(ex2[[1]]) == 40700, !anyNA(ex2[[1]]$ipwA), !anyNA(ex2[[1]]$ipwB),
          isTRUE(all.equal(ex2[[1]]$ipw9, A$ex[[1]]$ipw9)))

stack <- function(lst, col, rows = NULL) unlist(lapply(lst, function(d) if (is.null(rows)) d[[col]] else d[[col]][rows(d)]))
ws <- bind_rows(
  tibble(weights = "Primary (ipw9)", population = "Examined 40,700 (used in models)", !!!as.list(wsum(stack(ex2, "ipw9")))),
  tibble(weights = "Primary (ipw9)", population = "All 45,268 (estimated)", !!!as.list(wsum(stack(all2, "ipw9")))),
  tibble(weights = "Sensitivity A (+ gestational age, birthweight)", population = "Examined 40,700", !!!as.list(wsum(stack(ex2, "ipwA")))),
  tibble(weights = "Sensitivity B (live births, survival x examination)", population = "Examined 40,700", !!!as.list(wsum(stack(ex2, "ipwB"))))) %>%
  mutate(across(c(mean, min, p1, p99, max), ~ sprintf("%.3f", .x)))
print(ws, width = Inf)

adj <- paste(c("joint", red9), collapse = " + ")
fits <- list(`Primary (ipw9)` = fit_pool_cached(cache, "joint_adj", adj, "ipw9", data = A$ex),
             `Sensitivity A (+ gestational age, birthweight in the weight model)` = fit_pool_cached(cache, "t3_joint_ipwA", adj, "ipwA", data = ex2),
             `Sensitivity B (live births, survival x examination weights)` = fit_pool_cached(cache, "t3_joint_ipwB", adj, "ipwB", data = ex2))
stopifnot(fx(term_rr(fits[[1]], jt[["Both"]])) == "1.36 (1.04, 1.77)")
est <- imap_dfr(fits, function(f, m) tibble(model = m, exposure = names(jt),
  `aRR (95% CI)` = map_chr(jt, ~ fx(term_rr(f, .x))), aRR = map_dbl(jt, ~ term_rr(f, .x)[["rr"]]))) %>%
  group_by(exposure) %>% mutate(pct_change_vs_primary = sprintf("%+.1f%%", 100 * (aRR / aRR[1] - 1))) %>% ungroup() %>%
  mutate(n_cases = 700, n_obs = 40700)
print(est, n = Inf, width = Inf)

out <- bind_rows(
  ws %>% transmute(section = "Weight summary", model = weights, item = population,
                   value = sprintf("mean %s, min %s, 1st pct %s, 99th pct %s, max %s", mean, min, p1, p99, max)),
  est %>% transmute(section = "Four-level aRR vs neither", model, item = exposure,
                    value = sprintf("%s, change vs primary %s, %d cases / %s infants", `aRR (95% CI)`, pct_change_vs_primary, n_cases, fmt_n(n_obs))))
write_csv(out, file.path(rev_dir, "task3_censoring_weights.csv"))
cat("\nDone\n")
