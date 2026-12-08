# ==============================================================================
# 78-task2-clean-ga-rerun.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 2: rerun on cleaned gestational age
#
# 1. Confirms the current pipeline reproduces the primary estimate for both
#    patterns, aRR 1.36 (1.04, 1.77), from the 49 -> 50 output. Stops if not.
# 2. Cleaned analytic sample: birthweight under 300 g or over 6,000 g and
#    implausible gestational age (75 rule: over 44 weeks; under 20 weeks in an
#    infant weighing 500 g or more or surviving to 12 months; under 28 weeks
#    with birthweight over 2,500 g; 37 weeks or more with birthweight under
#    1,000 g) set to missing. Preterm, preterm3, the birthweight-for-
#    gestational-age z-score and SGA rebuilt as in 07 (SGA missing when
#    gestational age or birthweight is missing).
# 3. Reruns 49 (imputation, same seeds and settings) and 50 (weights) unchanged
#    on the cleaned sample in data/clean, and checks whether the imputed
#    covariates are identical to the current imputations.
# 4. Refits every model in the paper (v6.6) before and after.
#
# Input:  data/analytic_sample_corrected.RDS (07), data/weighted_long_m50y.RDS (50)
# Output: revision-dec2026/task2_before_after.csv
# ==============================================================================

source(if (file.exists("scripts/77-revision-helpers.R")) "scripts/77-revision-helpers.R" else "77-revision-helpers.R")
clean_dir <- file.path(in_dir, "clean")
dir.create(clean_dir, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. BASELINE: must reproduce 1.36 (1.04, 1.77)
# ------------------------------------------------------------------------------
cb <- new_cache(file.path(in_dir, "rev_fits_78_before.RDS"))
B <- load_imp(file.path(in_dir, "weighted_long_m50y.RDS"))
adj <- paste(c("joint", red9), collapse = " + ")
base <- fit_pool_cached(cb, "joint_adj", adj, "ipw9", data = B$ex)
got <- fx(term_rr(base, jt[["Both"]]))
cat("Primary model, both patterns:", got, "(target 1.36 (1.04, 1.77))\n")
if (got != "1.36 (1.04, 1.77)") stop("The current pipeline does not reproduce aRR 1.36 (1.04, 1.77). Stopping.")

# ------------------------------------------------------------------------------
# 2. CLEANED ANALYTIC SAMPLE
# ------------------------------------------------------------------------------
a <- readRDS(file.path(in_dir, "analytic_sample_corrected.RDS"))
stopifnot(nrow(a) == 45268)
a_clean <- a %>%
  mutate(bw_new = clean_bw(as.numeric(birthweight)),
         ga_new = ifelse(ga_bad(as.numeric(gest_age), as.numeric(birthweight), exclusion == 0), NA, as.numeric(gest_age)),
         birthweight = bw_new, gest_age = ga_new,
         preterm  = as.integer(gest_age < 37),
         preterm3 = case_when(gest_age < 32 ~ 2, gest_age < 37 ~ 1, gest_age >= 37 ~ 0)) %>%
  group_by(gest_age, infant_sex) %>%
  mutate(bw_for_ga_z = (birthweight - mean(birthweight, na.rm = TRUE)) / sd(birthweight, na.rm = TRUE),
         SGA = as.integer(bw_for_ga_z < -1.28)) %>%
  ungroup() %>%
  mutate(bw_for_ga_z = ifelse(is.na(gest_age) | is.na(birthweight), NA, bw_for_ga_z),
         SGA = ifelse(is.na(gest_age) | is.na(birthweight), NA_integer_, SGA)) %>%
  select(-bw_new, -ga_new)
stopifnot(identical(names(a_clean), names(a)), nrow(a_clean) == 45268,
          sum(ga_bad(as.numeric(a$gest_age), as.numeric(a$birthweight), a$exclusion == 0) & !is.na(a$ih1) & a$exclusion == 0) == 1507)
saveRDS(a_clean, file.path(clean_dir, "analytic_sample_corrected.RDS"))

# ------------------------------------------------------------------------------
# 3. RERUN 49 AND 50 UNCHANGED ON THE CLEANED SAMPLE (in data/clean)
# ------------------------------------------------------------------------------
run_unchanged <- function(script, wd) {
  cmd <- sprintf("setwd <- function(dir) base::setwd('%s'); source('%s')", normalizePath(wd), normalizePath(script))
  st <- system2("Rscript", c("-e", shQuote(cmd)), stdout = file.path(wd, paste0(basename(script), ".log")),
                stderr = file.path(wd, paste0(basename(script), ".log")))
  if (st != 0) stop(script, " failed, see ", file.path(wd, paste0(basename(script), ".log")))
}
sdir <- file.path(proj, "scripts")
if (!file.exists(file.path(clean_dir, "imputed_long_m50y.RDS"))) run_unchanged(file.path(sdir, "49-imputation-m50-with-outcome.R"), clean_dir)
if (!file.exists(file.path(clean_dir, "weighted_long_m50y.RDS"))) run_unchanged(file.path(sdir, "50-ipw-m50-with-outcome.R"), clean_dir)

il_b <- readRDS(file.path(in_dir, "imputed_long_m50y.RDS"))
il_a <- readRDS(file.path(clean_dir, "imputed_long_m50y.RDS"))
covs12 <- c("age", "bmi", "race", "educ", "income", "marital", "smoking", "parity", "dm", "chronic_htn", "infant_sex", "site")
same_imp <- identical(il_b[, c(".imp", "MOMID", "PREGID", "CHILDID", covs12)], il_a[, c(".imp", "MOMID", "PREGID", "CHILDID", covs12)])
cat("Imputed covariates identical before and after cleaning:", same_imp, "\n")
rm(il_b, il_a); invisible(gc())

# ------------------------------------------------------------------------------
# 4. EVERY MODEL IN THE PAPER, BEFORE AND AFTER
# ------------------------------------------------------------------------------
ca <- new_cache(file.path(in_dir, "rev_fits_78_after.RDS"))
A <- load_imp(file.path(clean_dir, "weighted_long_m50y.RDS"))
models <- function(cache, D) {
  bos <- lapply(D$ex, function(d) d[d$site == "5", ])
  oth <- lapply(D$ex, function(d) { d <- d[d$site != "5", ]; d$site <- droplevels(d$site); d })
  list(
    crude_joint = fit_pool_cached(cache, "crude_joint", "joint", NULL, data = D$ex),
    joint_adj   = fit_pool_cached(cache, "joint_adj", adj, "ipw9", data = D$ex),
    crude_mvm2n = fit_pool_cached(cache, "crude_mvm2n", "mvm2n", NULL, data = D$ex, keep = "^mvm2n$"),
    mvm2n_adj   = fit_pool_cached(cache, "mvm2n_adj", paste(c("mvm2n", red9), collapse = " + "), "ipw9", data = D$ex, keep = "^mvm2n$"),
    crude_ain   = fit_pool_cached(cache, "crude_ain", "ain", NULL, data = D$ex, keep = "^ain$"),
    ain_adj     = fit_pool_cached(cache, "ain_adj", paste(c("ain", red9), collapse = " + "), "ipw9", data = D$ex, keep = "^ain$"),
    crude_mvm3  = fit_pool_cached(cache, "crude_mvm3", "mvm3", NULL, data = D$ex, keep = "^mvm3"),
    mvm3_adj    = fit_pool_cached(cache, "mvm3_adj", paste(c("mvm3", red9), collapse = " + "), "ipw9", data = D$ex, keep = "^mvm3"),
    crude_ai3   = fit_pool_cached(cache, "crude_ai3", "ai3", NULL, data = D$ex, keep = "^ai3"),
    ai3_adj     = fit_pool_cached(cache, "ai3_adj", paste(c("ai3", red9), collapse = " + "), "ipw9", data = D$ex, keep = "^ai3"),
    bos_adj     = fit_pool_cached(cache, "bos_adj", paste(c("joint", setdiff(red9, "site")), collapse = " + "), "ipw9", data = bos),
    oth_adj     = fit_pool_cached(cache, "oth_adj", adj, "ipw9", data = oth),
    ih2_adj     = fit_pool_cached(cache, "ih2_adj", adj, "ipw9", outcome = "ih2", data = D$ex))
}
MB <- models(cb, B); MA <- models(ca, A)

rows <- function(M, D) {
  r <- list(); add <- function(tab, row, x, kind = "RR") r[[length(r) + 1]] <<- tibble(table = tab, row, kind, est = x[[1]], lci = x[[2]], uci = x[[3]])
  for (e in names(jt)) { add("Table 2, unadjusted", e, term_rr(M$crude_joint, jt[[e]])); add("Table 2, adjusted", e, term_rr(M$joint_adj, jt[[e]])) }
  for (k in c("RERI", "AP", "Ratio of RRs")) {
    add("Table 2, unadjusted", k, inter(M$crude_joint)[[k]], if (k == "Ratio of RRs") "RR" else "additive")
    add("Table 2, adjusted", k, inter(M$joint_adj)[[k]], if (k == "Ratio of RRs") "RR" else "additive") }
  add("eTable 2, unadjusted", "Any MVM vs none", term_rr(M$crude_mvm2n, "mvm2n")); add("eTable 2, adjusted", "Any MVM vs none", term_rr(M$mvm2n_adj, "mvm2n"))
  add("eTable 2, unadjusted", "Any AI vs none", term_rr(M$crude_ain, "ain")); add("eTable 2, adjusted", "Any AI vs none", term_rr(M$ain_adj, "ain"))
  for (l in c("Low", "High")) {
    add("eTable 3, unadjusted", paste("MVM grade", l), term_rr(M$crude_mvm3, paste0("mvm3", l))); add("eTable 3, adjusted", paste("MVM grade", l), term_rr(M$mvm3_adj, paste0("mvm3", l)))
    add("eTable 3, unadjusted", paste("AI stage", l), term_rr(M$crude_ai3, paste0("ai3", l))); add("eTable 3, adjusted", paste("AI stage", l), term_rr(M$ai3_adj, paste0("ai3", l))) }
  for (e in names(jt)) { add("eTable 4, Boston", e, term_rr(M$bos_adj, jt[[e]])); add("eTable 4, other 11 sites", e, term_rr(M$oth_adj, jt[[e]])) }
  for (e in names(jt)) add("eTable 5, definite or suspect IH", e, term_rr(M$ih2_adj, jt[[e]]))
  for (e in names(jt)) { x <- term_rr(M$joint_adj, jt[[e]]); add("eTable 6, E-value", e, c(ev(x[["rr"]]), ev_ci(x[["lci"]], x[["uci"]]), NA), "E-value") }
  xb <- term_rr(M$joint_adj, jt[["Both"]])
  add("eTable 6, maternal angioma bound", "Both", c(bound(xb[["rr"]]), bound(xb[["lci"]]), NA), "bound")
  d1 <- D$ex[[1]]
  for (j in levels(d1$joint)) {
    s <- d1[d1$joint == j, ]
    add("Table 1, preterm birth %", j, c(100 * mean(s$preterm, na.rm = TRUE), sum(!is.na(s$preterm)), NA), "descriptive")
    add("Table 1, SGA %", j, c(100 * mean(s$SGA, na.rm = TRUE), sum(!is.na(s$SGA)), NA), "descriptive") }
  bind_rows(r)
}
fmt_kind <- function(k, e, l, u) case_when(k %in% c("RR", "additive") ~ f2(e, l, u),
                                           k == "E-value" ~ sprintf("%.2f (CI bound %.2f)", e, l),
                                           k == "bound" ~ sprintf("%.2f (lower CI %.2f)", e, l),
                                           k == "descriptive" ~ sprintf("%.1f%% (n = %s)", e, fmt_n(l)))
ba <- rows(MB, B) %>% rename(est_b = est, lci_b = lci, uci_b = uci) %>%
  left_join(rows(MA, A) %>% rename(est_a = est, lci_a = lci, uci_a = uci), by = c("table", "row", "kind")) %>%
  mutate(Before = fmt_kind(kind, est_b, lci_b, uci_b), After = fmt_kind(kind, est_a, lci_a, uci_a),
         change = case_when(kind %in% c("additive", "descriptive") ~ sprintf("%+.2f", est_a - est_b),
                            TRUE ~ sprintf("%+.1f%%", 100 * (est_a - est_b) / est_b)),
         identical = Before == After) %>%
  select(table, row, Before, After, change, identical)
ba <- bind_rows(ba, tibble(table = "Imputation", row = "Imputed covariates identical before and after cleaning",
                           Before = "", After = "", change = "", identical = same_imp))
write_csv(ba, file.path(rev_dir, "task2_before_after.csv"))
print(ba, n = Inf, width = Inf)
cat("\nDone\n")
