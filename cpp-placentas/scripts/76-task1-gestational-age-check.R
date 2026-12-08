# ==============================================================================
# 76-task1-gestational-age-check.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 1 (descriptive only, nothing is rerun)
#
# Gestational age is the raw CPP variable C1101 (renamed gest_age in 07, with
# no cleaning). This script:
#   1. checks the 07 cohort (45,268 singletons, 40,700 examined, 700 IH)
#   2. tabulates the full distribution of C1101 in the 45,268 and the 40,700
#   3. counts values under 20 weeks, over 44 weeks and over 45 weeks, by vital
#      status and by placental injury pattern
# Vital status: examined at 12 months, alive without an examination, foetal
# death (C1092 codes 1, 2, 3, 11, 12, no Apgar and no cry, as 69), or death
# after live birth (all other deaths).
#
# Input:  data/analytic_sample_corrected.RDS (from 07), data/ncppbasa.sas7bdat
# Output: revision-dec2026/task1_ga_distribution.csv
#         revision-dec2026/task1_ga_counts.csv
#         revision-dec2026/task1_ga_pipeline.csv
# ==============================================================================

library(tidyverse)
library(haven)

in_dir  <- if (dir.exists("/Users/wongjj/Downloads")) "/Users/wongjj/Downloads" else "data"
out_dir <- if (basename(getwd()) == "scripts") "../revision-dec2026" else "revision-dec2026"
dir.create(out_dir, showWarnings = FALSE)
cn <- function(x) { x <- as.character(x); x[x %in% c(".u", ".U", "u", "U")] <- NA; suppressWarnings(as.numeric(x)) }
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
pct <- function(k, n) ifelse(n == 0, "0.0% (0/0)", sprintf("%.1f%% (%s/%s)", 100 * k / n, fmt_n(k), fmt_n(n)))

# ------------------------------------------------------------------------------
# COHORT (07) AND RAW C1101, C1092
# ------------------------------------------------------------------------------
a <- readRDS(file.path(in_dir, "analytic_sample_corrected.RDS"))
raw <- read_sas(file.path(in_dir, "ncppbasa.sas7bdat"), col_select = c(MOMID, PREGID, CHILDID, C1101, C1092, C1095)) %>%
  mutate(C1101 = cn(C1101), C1092 = cn(C1092), C1095 = cn(C1095))
a <- a %>% left_join(raw, by = c("MOMID", "PREGID", "CHILDID"))
stopifnot(nrow(a) == 45268,
          sum(!is.na(a$ih1) & a$exclusion == 0) == 40700,
          sum(a$ih1[!is.na(a$ih1) & a$exclusion == 0]) == 700,
          isTRUE(all.equal(as.numeric(a$gest_age), a$C1101)))   # gest_age is C1101 unchanged

a <- a %>% mutate(
  vital = case_when(!is.na(ih1) & exclusion == 0 ~ "Examined at 12 months",
                    exclusion == 0 ~ "Alive, no 12-month examination",
                    C1092 %in% c(1, 2, 3, 11, 12) ~ "Foetal death",
                    TRUE ~ "Death after live birth"),
  vital = factor(vital, c("Examined at 12 months", "Alive, no 12-month examination", "Foetal death", "Death after live birth")),
  mvm2n = as.numeric(as.character(mvm2)), ain = as.numeric(as.character(ai)),
  pattern = factor(case_when(mvm2n == 0 & ain == 0 ~ "Neither", mvm2n == 1 & ain == 0 ~ "Maternal vascular malperfusion only",
                             mvm2n == 0 & ain == 1 ~ "Acute inflammation only", TRUE ~ "Both"),
                   c("Neither", "Maternal vascular malperfusion only", "Acute inflammation only", "Both")),
  ga = C1101)
vt <- table(a$vital); print(vt)
stopifnot(vt[["Foetal death"]] == 729, vt[["Death after live birth"]] == 1105, vt[["Alive, no 12-month examination"]] == 2734)
ex <- a$vital == "Examined at 12 months"

# ------------------------------------------------------------------------------
# 2. FULL DISTRIBUTION OF C1101 (every value, plus missing)
# ------------------------------------------------------------------------------
lev <- c(sort(unique(a$ga[!is.na(a$ga)])), NA)
dist_of <- function(x) map_int(lev, ~ if (is.na(.x)) sum(is.na(x)) else sum(x == .x, na.rm = TRUE))
n45 <- dist_of(a$ga); n40 <- dist_of(a$ga[ex])
dist <- tibble(gestational_age_weeks = ifelse(is.na(lev), "Missing", as.character(lev)),
               n_45268 = n45, pct_45268 = round(100 * n45 / 45268, 2), cum_pct_45268 = round(100 * cumsum(n45) / 45268, 2),
               n_40700 = n40, pct_40700 = round(100 * n40 / 40700, 2), cum_pct_40700 = round(100 * cumsum(n40) / 40700, 2))
q <- function(x) quantile(x, c(0, .001, .005, .01, .05, .25, .5, .75, .95, .99, .995, .999, 1), na.rm = TRUE, type = 7)
pcts <- tibble(statistic = names(q(a$ga)), `All 45,268` = q(a$ga), `Examined 40,700` = q(a$ga[ex]))
print(dist, n = Inf); print(pcts)
write_csv(dist, file.path(out_dir, "task1_ga_distribution.csv"))

# ------------------------------------------------------------------------------
# 3. COUNTS UNDER 20, OVER 44, OVER 45 WEEKS, BY VITAL STATUS AND PATTERN
# ------------------------------------------------------------------------------
cuts <- list(`Under 20 weeks` = function(g) !is.na(g) & g < 20,
             `Over 44 weeks (45 or more)` = function(g) !is.na(g) & g > 44,
             `Over 45 weeks (46 or more)` = function(g) !is.na(g) & g > 45,
             `Missing` = function(g) is.na(g))
row_for <- function(d, group_type, group) {
  map_dfr(names(cuts), function(cname) {
    k <- cuts[[cname]](d$ga)
    tibble(group_type, group, cutoff = cname, n_group = nrow(d), value = pct(sum(k), nrow(d)), count = sum(k),
           median_birthweight_g = if (sum(k & !is.na(d$C1095)) > 0) median(d$C1095[k], na.rm = TRUE) else NA_real_,
           ih_cases = if (all(is.na(d$ih1[k]))) NA_real_ else sum(d$ih1[k], na.rm = TRUE))
  })
}
counts <- bind_rows(
  row_for(a, "All", "All 45,268"),
  map_dfr(levels(a$vital), ~ row_for(a[a$vital == .x, ], "Vital status", .x)),
  map_dfr(levels(a$pattern), ~ row_for(a[a$pattern == .x, ], "Placental injury pattern, all 45,268", .x)),
  map_dfr(levels(a$pattern), ~ row_for(a[ex & a$pattern == .x, ], "Placental injury pattern, examined 40,700", .x)))
write_csv(counts, file.path(out_dir, "task1_ga_counts.csv"))
print(counts %>% select(group_type, group, cutoff, value, median_birthweight_g, ih_cases), n = Inf, width = Inf)

# ------------------------------------------------------------------------------
# 4. WHERE GESTATIONAL AGE ENTERS THE PIPELINE (from reading the scripts)
# ------------------------------------------------------------------------------
pipe <- tribble(
  ~step, ~script, ~uses_gestational_age, ~detail,
  "Cohort build", "07-load-clean-corrected.R", "Yes", "C1101 renamed gest_age (no cleaning). Derives preterm (<37 wk), preterm3 (<32, 32-36, >=37) and the SGA z-score (birthweight standardised within gestational week x infant sex, SGA if z < -1.28).",
  "Imputation", "49-imputation-m50-with-outcome.R", "No", "gest_age, birthweight and plurality removed from the MICE model. Preterm, SGA and the z-score are carried along unchanged, not predictors.",
  "Censoring weights", "50-ipw-m50-with-outcome.R; 71, 72 (9 covariates)", "No", "Denominator: both placental patterns plus covariates only.",
  "Outcome models", "51-54, 70-73", "No", "No reference to gest_age, preterm, SGA or birthweight.",
  "Table 1 and eTable 1", "67, 68, 75", "Yes (descriptive only)", "Gestational age, preterm birth and SGA rows. 75 sets implausible gestational age to missing (manuscript v6.6).",
  "Sensitivity analysis", "74", "Yes", "Excludes 1,507 examined infants with improbable gestational age.")
write_csv(pipe, file.path(out_dir, "task1_ga_pipeline.csv"))
cat("\nDone\n")
