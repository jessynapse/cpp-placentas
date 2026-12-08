# ==============================================================================
# 91-task4-censoring-weights.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 4 (updated specification): censoring weights
#
# Primary weights (unchanged specification): stabilised, within each
#   imputation on all 45,268, denominator = both placental patterns + 9
#   covariates, numerator = intercept only. Task 3 primary imputation (87).
# Sensitivity A: denominator also includes cleaned gestational age and
#   birthweight, imputed in the 87 gabw imputation (not fully observed), as
#   restricted cubic splines with 4 knots (5th, 35th, 65th, 95th
#   percentiles), and a version with linear terms. Outcome model unchanged.
#   Because A uses a different imputation (gestational age and birthweight
#   added), the primary weights are also applied to the gabw imputation, so
#   the weight model and the imputation model can be separated.
# Sensitivity A2: A (splines) truncated at the 1st and 99th percentiles of
#   the examined infants' weights, within each imputation.
# Sensitivity B: live births only (729 foetal deaths dropped), weight = w1 x
#   w2, each stabilised: w1 survival to 12 months among live births, w2
#   examination among survivors (both placental patterns + 9 covariates).
# Weight summaries: among the 40,700 examined infants (the weights used),
#   pooled over the 50 imputations, with the range across imputations.
# Diagnostics: predicted probability of being examined (denominator model) by
#   gestational age group (imputed gestational age, gabw), all 45,268 and
#   examined, flagging any group whose minimum is under 0.05.
# Outcome model throughout: four-level pattern + 9 covariates, modified
#   Poisson GEE, exchangeable, clustered on MOMID, Rubin's rules.
#
# Input:  data/rev3/primary/imputed_long.RDS, data/rev3/gabw/imputed_long.RDS
# Output: revision-dec2026/task4_weight_summary.csv, task4_estimates.csv,
#         task4_diagnostics.csv
# ==============================================================================

source(if (file.exists("scripts/88-revision-helpers-v2.R")) "scripts/88-revision-helpers-v2.R" else "88-revision-helpers-v2.R")
cp <- new_cache(file.path(in_dir, "rev_fits_rev3_primary.RDS"))   # shared with 89
cg <- new_cache(file.path(in_dir, "rev_fits_rev3_gabw.RDS"))
adj <- paste(c("joint", red9), collapse = " + ")

# Denominator probabilities and stabilised weights
pden <- function(d, covs, outcome = "ih_obs", rows = rep(TRUE, nrow(d))) {
  f <- as.formula(paste(outcome, "~ mvm2 + ai +", paste(covs, collapse = " + ")))
  out <- rep(NA_real_, nrow(d))
  out[rows] <- predict(glm(f, data = d[rows, ], family = binomial(link = "logit")), type = "response")
  out
}
trunc_ex <- function(d, col) {
  ex <- !is.na(d$ih1) & d$exclusion == 0
  lim <- quantile(d[[col]][ex], c(.01, .99), names = FALSE)
  pmin(pmax(d[[col]], lim[1]), lim[2])
}

# ---- Primary imputation: primary weights and Sensitivity B --------------------
P <- load_rev3("primary")
P$all <- lapply(P$all, function(d) {
  d$surv <- as.integer(d$exclusion == 0)
  w1 <- rw(d, red9, outcome = "surv", rows = d$foetal == 0)
  w2 <- rw(d, red9, outcome = "ih_obs", rows = d$exclusion == 0)
  d$ipwB <- w1 * w2; d })
P$ex <- examined(P$all)
stopifnot(!anyNA(P$ex[[1]]$ipwB))

# ---- gabw imputation: Sensitivity A and A2 ------------------------------------
G <- load_rev3("gabw")
gs <- c(paste0("ga_s", 1:3), paste0("bw_s", 1:3))
G$all <- lapply(G$all, function(d) {
  d <- bind_cols(d, rcs4(d$ga, "ga_s"), rcs4(d$bw, "bw_s"))
  pn <- mean(d$ih_obs)
  d$p_9   <- pden(d, red9)
  d$p_rcs <- pden(d, c(red9, gs))
  d$p_lin <- pden(d, c(red9, "ga", "bw"))
  d$ipwA_rcs <- pn / d$p_rcs; d$ipwA_lin <- pn / d$p_lin
  d$ipwA2_rcs <- trunc_ex(d, "ipwA_rcs")
  d })
stopifnot(isTRUE(all.equal(G$all[[1]]$ipw9, mean(G$all[[1]]$ih_obs) / G$all[[1]]$p_9)))   # same as rw()
G$ex <- examined(G$all)

# ---- Weight summaries -------------------------------------------------------------
ws <- bind_rows(
  weight_summary(P$ex, "ipw9", "Primary (patterns + 9 covariates)"),
  weight_summary(G$ex, "ipw9", "Primary specification, gabw imputation (reference for A)"),
  weight_summary(G$ex, "ipwA_rcs", "Sensitivity A, + gestational age and birthweight (splines)"),
  weight_summary(G$ex, "ipwA_lin", "Sensitivity A, + gestational age and birthweight (linear)"),
  weight_summary(G$ex, "ipwA2_rcs", "Sensitivity A2, splines truncated at 1st and 99th percentiles"),
  weight_summary(P$ex, "ipwB", "Sensitivity B, live births (survival x examination)"))
write_csv(fmt_ws(ws), file.path(rev_dir, "task4_weight_summary.csv"))
print(fmt_ws(ws), n = Inf, width = Inf)

# ---- Diagnostics: predicted probability of being examined, by gestational age --
gag <- function(g) factor(case_when(g < 28 ~ "Under 28", g < 32 ~ "28-31", g < 37 ~ "32-36", TRUE ~ "37 or more"),
                          c("Under 28", "28-31", "32-36", "37 or more"))
diag <- map_dfr(c(`Primary (patterns + 9 covariates)` = "p_9", `Sensitivity A (splines)` = "p_rcs",
                  `Sensitivity A (linear)` = "p_lin"), function(pc) {
  map_dfr(c(`All 45,268` = "all", `Examined 40,700` = "ex"), function(pop) {
    st <- bind_rows(lapply(G$all, function(d) {
      d <- if (pop == "ex") d[!is.na(d$ih1) & d$exclusion == 0, ] else d
      d %>% mutate(group = gag(ga)) %>% group_by(group) %>%
        summarise(n = n(), mean_p = mean(.data[[pc]]), min_p = min(.data[[pc]]), p1_p = q(.data[[pc]], .01),
                  median_p = median(.data[[pc]]), max_weight = max(mean(d$ih_obs) / .data[[pc]]), .groups = "drop")
    }), .id = "imp")
    st %>% group_by(group) %>% summarise(
      n_per_imputation = sprintf("%.0f", mean(n)), mean_p = sprintf("%.3f", mean(mean_p)), median_p = sprintf("%.3f", mean(median_p)),
      p1_p = sprintf("%.3f", mean(p1_p)), min_p = sprintf("%.3f", min(min_p)),
      largest_weight = sprintf("%.2f", max(max_weight)), flag_min_under_0.05 = ifelse(min(min_p) < 0.05, "YES", ""), .groups = "drop") %>%
      mutate(population = pop)
  }, .id = "population_label") %>% mutate(model = pc)
}, .id = "denominator_model") %>%
  transmute(denominator_model, population = population_label, gestational_age = group, n_per_imputation,
            mean_p, median_p, p1_p, min_p, largest_weight, flag_min_under_0.05)
write_csv(diag, file.path(rev_dir, "task4_diagnostics.csv"))
print(diag, n = Inf, width = Inf)

# ---- Four-level aRRs, side by side --------------------------------------------------
fits <- list(
  `Primary` = fit_pool_cached(cp, "joint_adj", adj, "ipw9", data = P$ex),
  `Primary weights, gabw imputation` = fit_pool_cached(cg, "g_joint_ipw9", adj, "ipw9", data = G$ex),
  `Sensitivity A (splines)` = fit_pool_cached(cg, "g_joint_ipwA_rcs", adj, "ipwA_rcs", data = G$ex),
  `Sensitivity A (linear)` = fit_pool_cached(cg, "g_joint_ipwA_lin", adj, "ipwA_lin", data = G$ex),
  `Sensitivity A2 (splines, truncated)` = fit_pool_cached(cg, "g_joint_ipwA2_rcs", adj, "ipwA2_rcs", data = G$ex),
  `Sensitivity B (live births)` = fit_pool_cached(cp, "p_joint_ipwB", adj, "ipwB", data = P$ex))
est <- bind_rows(
  tibble(exposure = "Neither", !!!setNames(as.list(rep("1.00 (Reference)", length(fits))), names(fits))),
  map_dfr(names(jt), function(e) tibble(exposure = e, !!!map(fits, ~ fx(term_rr(.x, jt[[e]]))))))
ch <- map_dfr(names(jt), function(e) { r <- map_dbl(fits, ~ term_rr(.x, jt[[e]])[["rr"]])
  tibble(exposure = e, !!!as.list(setNames(sprintf("%+.1f%%", 100 * (r / r[1] - 1)), paste("change vs primary:", names(fits))))) })
est <- est %>% left_join(ch, by = "exposure") %>% select(-`change vs primary: Primary`) %>% mutate(n_cases = 700, n_obs = 40700)
write_csv(est, file.path(rev_dir, "task4_estimates.csv"))
print(est, width = Inf)
cat("\nDone\n")
