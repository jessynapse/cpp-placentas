# ==============================================================================
# 89-task3-before-after.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 3: every estimate in the paper, before and after
#
# Before: current pipeline (07 -> 49 -> 50, rebuilt unchanged in this session,
#         reproduced by 86), primary weights re-estimated with 9 covariates.
# After:  Task 3 imputation (87 primary): cleaned gestational age and
#         birthweight, BMI, diabetes and chronic hypertension removed from the
#         imputation model, outcome imputed then discarded. Weights: same
#         specification (both placental patterns + 9 covariates).
# Models: Table 2 (unadjusted and adjusted, RERI, AP, ratio of RRs), eTable 2
#         (any vs none), eTable 3 (grade and stage), eTable 4 (Boston, other
#         11 sites), eTable 5 (definite or suspect IH), eTable 6 (E-values,
#         maternal angioma bound), and the Table 1 preterm and SGA rows.
#
# Input:  data/weighted_long_m50y.RDS (before), data/rev3/primary/imputed_long.RDS (after)
# Output: revision-dec2026/task3_before_after.csv
# ==============================================================================

source(if (file.exists("scripts/88-revision-helpers-v2.R")) "scripts/88-revision-helpers-v2.R" else "88-revision-helpers-v2.R")
cb <- new_cache(file.path(in_dir, "rev_fits_86_baseline.RDS"))   # shares the 86 primary fit
ca <- new_cache(file.path(in_dir, "rev_fits_rev3_primary.RDS"))
B <- load_imp(file.path(in_dir, "weighted_long_m50y.RDS"))
A <- load_rev3("primary")
adj <- paste(c("joint", red9), collapse = " + ")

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
stopifnot(fx(term_rr(MB$joint_adj, jt[["Both"]])) == "1.36 (1.04, 1.77)")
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
write_csv(ba, file.path(rev_dir, "task3_before_after.csv"))
print(ba, n = Inf, width = Inf)
cat("\nDone\n")
