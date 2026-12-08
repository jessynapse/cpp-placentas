# ==============================================================================
# 81-task5-boston.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 5: Boston heterogeneity
#
# Uses the cleaned-gestational-age rerun (78, data/clean), the primary
# 9-covariate model and the primary weights (ipw9).
#   1. Product term between the four-level pattern and a Boston indicator,
#      coded as three columns (Boston x MVM only, Boston x AI only, Boston x
#      both). Study site stays in the model and carries the Boston main
#      effect. Ratio of aRRs (Boston vs other 11 sites) = exp(product term),
#      with the site-specific aRRs from the same model.
#   2. Leave-one-site-out: the primary model refitted 12 times, each time
#      without one site (weights as in the primary analysis).
#
# Input:  data/clean/weighted_long_m50y.RDS
# Output: revision-dec2026/task5_boston.csv
# ==============================================================================

source(if (file.exists("scripts/77-revision-helpers.R")) "scripts/77-revision-helpers.R" else "77-revision-helpers.R")
cache <- new_cache(file.path(in_dir, "rev_fits_78_after.RDS"))
A <- load_imp(file.path(in_dir, "clean", "weighted_long_m50y.RDS"))
site_names <- c("5" = "Boston", "10" = "Buffalo", "15" = "New Orleans", "31" = "New York (Columbia)",
                "37" = "Baltimore", "45" = "Virginia", "50" = "Minnesota", "55" = "New York Medical College",
                "60" = "Oregon", "66" = "Pennsylvania", "71" = "Providence", "82" = "Tennessee")

ex <- lapply(A$ex, function(d) d %>% mutate(int_mvm = boston * (joint == "MVM only"), int_ai = boston * (joint == "AI only"),
                                            int_both = boston * (joint == "Both MVM and AI")))
adj <- paste(c("joint", red9), collapse = " + ")
prim <- fit_pool_cached(cache, "joint_adj", adj, "ipw9", data = A$ex)
stopifnot(fx(term_rr(prim, jt[["Both"]])) == "1.36 (1.04, 1.77)")
pt <- fit_pool_cached(cache, "t5_product", paste(adj, "+ int_mvm + int_ai + int_both"), "ipw9", data = ex, keep = "^joint|^int_")
ints <- c(`Maternal vascular malperfusion only` = "int_mvm", `Acute inflammation only` = "int_ai", Both = "int_both")
d1 <- A$ex[[1]]
prod <- map_dfr(names(jt), function(e) tibble(
  exposure = e,
  `Other 11 sites, aRR (95% CI)` = fx(term_rr(pt, jt[[e]])),
  `Boston, aRR (95% CI)` = fx(contrast(pt, c(jt[[e]], ints[[e]]))),
  `Ratio of aRRs, Boston vs other 11 sites (95% CI)` = fx(term_rr(pt, ints[[e]])),
  boston_cases = sum(d1$ih1[d1$boston == 1 & d1$joint == sub("^joint", "", jt[[e]])]),
  boston_n = sum(d1$boston == 1 & d1$joint == sub("^joint", "", jt[[e]]))))
print(prod, width = Inf)

loso <- map_dfr(names(site_names), function(s) {
  dl <- lapply(A$ex, function(d) { d <- d[as.character(d$site) != s, ]; d$site <- droplevels(d$site); d })
  f <- fit_pool_cached(cache, paste0("t5_loso_", s), adj, "ipw9", data = dl)
  tibble(site_left_out = paste(s, site_names[[s]]), n_obs = nrow(dl[[1]]), n_cases = sum(dl[[1]]$ih1),
         `Both vs neither, aRR (95% CI)` = fx(term_rr(f, jt[["Both"]])),
         `MVM only vs neither` = fx(term_rr(f, jt[[1]])), `AI only vs neither` = fx(term_rr(f, jt[[2]])))
})
print(loso, n = Inf, width = Inf)

out <- bind_rows(
  prod %>% pivot_longer(-exposure, names_to = "item", values_transform = as.character) %>%
    transmute(section = "Product term, pattern x Boston (9-covariate model, 700 cases / 40,700 infants)", row = exposure, item, value),
  loso %>% pivot_longer(-site_left_out, names_to = "item", values_transform = as.character) %>%
    transmute(section = "Leave one site out", row = site_left_out, item, value),
  tibble(section = "Leave one site out", row = "None (primary)", item = "Both vs neither, aRR (95% CI)", value = fx(term_rr(prim, jt[["Both"]]))))
write_csv(out, file.path(rev_dir, "task5_boston.csv"))
cat("\nDone\n")
