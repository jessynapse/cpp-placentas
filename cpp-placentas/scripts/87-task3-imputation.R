# ==============================================================================
# 87-task3-imputation.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 3: imputation on the cleaned data
#
# Copy of 49 (same seeds 12345 to 12354, 10 chains x 5 = 50 imputations,
# maxit 10, mice defaults, same fully observed variables) with these changes:
#   1. Cleaned data: birthweight under 300 g or over 6,000 g and implausible
#      gestational age (75 rule: over 44 weeks; under 20 weeks in an infant
#      weighing 500 g or more or surviving to 12 months; under 28 weeks with
#      birthweight over 2,500 g; 37 weeks or more with birthweight under
#      1,000 g) set to missing. Preterm, preterm3, the birthweight-for-
#      gestational-age z-score and SGA rebuilt as in 07 (missing when
#      gestational age or birthweight is missing).
#   2. Pre-pregnancy BMI, pre-pregnancy diabetes and chronic hypertension
#      removed from the imputation model.
#   3. The outcome stays in the model as in 49: ih1_mi (copy of ih1) is
#      imputed for unexamined infants and then discarded, ih_obs is a
#      predictor. The analysis uses the original, unimputed ih1.
# Variant (command-line argument):
#   primary -> as above. Gestational age and birthweight not in the model.
#   gabw    -> as above, plus cleaned gestational age and birthweight imputed
#              (predictive mean matching, the mice default), for the Task 4
#              Sensitivity A weights only. Unimputed copies are kept.
#
# Input:  data/analytic_sample_corrected.RDS (07)
# Output: data/rev3/analytic_sample_clean.RDS, data/rev3/<variant>/imputed_long.RDS,
#         data/rev3/<variant>/mice_chain_XX.RDS, mice_convergence.pdf
# ==============================================================================

suppressPackageStartupMessages({ library(tidyverse); library(mice); library(parallel) })
variant <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(variant)) variant <- "primary"
stopifnot(variant %in% c("primary", "gabw"))
test <- Sys.getenv("R87_TEST") == "1"   # quick check: 2 chains x 1 imputation, maxit 1, separate folder
proj <- if (basename(getwd()) == "scripts") ".." else "."
in_dir <- file.path(proj, "data"); rev3 <- file.path(in_dir, "rev3"); out <- file.path(rev3, paste0(if (test) "test_" else "", variant))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. CLEANED ANALYTIC SAMPLE
# ------------------------------------------------------------------------------
df <- readRDS(file.path(in_dir, "analytic_sample_corrected.RDS"))
stopifnot(nrow(df) == 45268)
bw0 <- as.numeric(df$birthweight); ga0 <- as.numeric(df$gest_age)
bw1 <- ifelse(!is.na(bw0) & (bw0 < 300 | bw0 > 6000), NA, bw0)
bad <- !is.na(ga0) & (ga0 > 44 | (ga0 < 20 & ((!is.na(bw1) & bw1 >= 500) | df$exclusion == 0)) |
                      (ga0 >= 20 & ga0 <= 44 & !is.na(bw1) & ((ga0 < 28 & bw1 > 2500) | (ga0 >= 37 & bw1 < 1000))))
stopifnot(sum(bad & !is.na(df$ih1) & df$exclusion == 0) == 1507)
df <- df %>%
  mutate(birthweight = bw1, gest_age = ifelse(bad, NA, ga0),
         preterm  = as.integer(gest_age < 37),
         preterm3 = case_when(gest_age < 32 ~ 2, gest_age < 37 ~ 1, gest_age >= 37 ~ 0)) %>%
  group_by(gest_age, infant_sex) %>%
  mutate(bw_for_ga_z = (birthweight - mean(birthweight, na.rm = TRUE)) / sd(birthweight, na.rm = TRUE),
         SGA = as.integer(bw_for_ga_z < -1.28)) %>%
  ungroup() %>%
  mutate(bw_for_ga_z = ifelse(is.na(gest_age) | is.na(birthweight), NA, bw_for_ga_z),
         SGA = ifelse(is.na(gest_age) | is.na(birthweight), NA_integer_, SGA))
saveRDS(df, file.path(rev3, "analytic_sample_clean.RDS"))
cat("Gestational age missing after cleaning:", sum(is.na(df$gest_age)), " birthweight missing:", sum(is.na(df$birthweight)), "\n")

# ------------------------------------------------------------------------------
# 2. FACTOR CODING (as 49)
# ------------------------------------------------------------------------------
df2 <- df %>%
  mutate(
    mvm3        = factor(mvm3,        levels = 0:2, labels = c("None","Low","High")),
    ai3         = factor(ai3,         levels = 0:2, labels = c("None","Low","High")),
    smoking     = factor(smoking,     levels = 0:2, labels = c("Non-smoker","1-19/day","20+/day")),
    parity      = factor(parity,      levels = 0:4, labels = c("0","1","2","3","4+")),
    plurality   = factor(plurality,   levels = 1:2, labels = c("Singleton","Multiple")),
    income      = factor(income,      levels = 1:7,
                         labels = c("<=$1,999","$2,000-$3,999","$4,000-$5,999","$6,000-$7,999",
                                    "$8,000-$9,999","$10,000-$14,999",">=$15,000")),
    educ        = factor(educ,        levels = 0:3, labels = c("<HS","Some HS","HS grad","College+")),
    marital     = factor(marital,     levels = 0:2, labels = c("Married/CL","Single","Wid/Div/Sep")),
    race        = factor(race,        levels = c(1,2,4,8), labels = c("White","Black","Puerto Rican","Other")),
    infant_sex  = factor(infant_sex,  levels = 0:1, labels = c("Female","Male")),
    site        = factor(site),
    ih1_mi      = factor(ih1, levels = 0:1, labels = c("No","Yes")),
    ih_obs      = factor(as.integer(!is.na(ih1) & exclusion == 0), levels = 0:1, labels = c("No","Yes")),
    gest_age    = as.numeric(gest_age),
    birthweight = as.numeric(birthweight))

# ------------------------------------------------------------------------------
# 3. MICE (49 settings)
# ------------------------------------------------------------------------------
vars_to_impute <- c("mvm", "mvm3", "mvm2", "ai", "ai3",
                    "age", "smoking", "parity", "income", "educ", "marital", "infant_sex", "race",
                    "site", "ih1_mi", "ih_obs",                       # REVISION: bmi, dm, chronic_htn removed
                    if (variant == "gabw") c("gest_age", "birthweight"))
df_mi <- df2 %>% select(all_of(vars_to_impute))
ini  <- mice(df_mi, maxit = 0, seed = 12345)
meth <- ini$method; pred <- ini$predictorMatrix
fully_obs <- c("mvm","mvm3","mvm2","ai","ai3","age","race","site","ih_obs")
stopifnot(all(colSums(is.na(df_mi[, fully_obs])) == 0))
meth[fully_obs] <- ""; pred[fully_obs, ] <- 0
cat("Variant:", variant, " variables:", ncol(df_mi), " rows:", nrow(df_mi), "\nMethods:\n"); print(meth[meth != ""])

n_cores <- min(4, detectCores())
imp_list <- mclapply(if (test) 1:2 else 1:10, function(k) {
  f <- file.path(out, sprintf("mice_chain_%02d.RDS", k))
  if (file.exists(f)) return(readRDS(f))
  res <- mice(df_mi, m = if (test) 1 else 5, method = meth, predictorMatrix = pred, seed = 12344 + k,
              maxit = if (test) 1 else 10, printFlag = FALSE)
  saveRDS(res, f); res
}, mc.cores = n_cores)
failed <- sapply(imp_list, function(x) !inherits(x, "mids"))
if (any(failed)) stop("MICE chain(s) failed: ", paste(which(failed), collapse = ", "))
df_imp <- Reduce(ibind, imp_list)
pdf(file.path(out, "mice_convergence.pdf"), width = 12, height = 8); plot(df_imp); dev.off()

# ------------------------------------------------------------------------------
# 4. LONG DATASET: imputed outcome discarded, unimputed variables added back
# ------------------------------------------------------------------------------
long <- complete(df_imp, "long", include = TRUE) %>% select(-ih1_mi, -ih_obs)
reps <- df_imp$m + 1
for (v in c("MOMID", "PREGID", "CHILDID", "ih1", "ih2", "exclusion", "preterm", "preterm3", "SGA", "bw_for_ga_z",
            "labor_onset", "chorangioma", "mvm_villous", "mvm_vascular"))
  long[[v]] <- rep(df2[[v]], times = reps)
if (variant == "primary") {
  long$gest_age <- rep(df2$gest_age, times = reps); long$birthweight <- rep(df2$birthweight, times = reps)
} else {
  long$gest_age_obs <- rep(df2$gest_age, times = reps); long$birthweight_obs <- rep(df2$birthweight, times = reps)
}
chk <- c("age", "smoking", "parity", "income", "educ", "marital", "infant_sex", "race", "site",
         if (variant == "gabw") c("gest_age", "birthweight"))
n_left <- sapply(chk, function(v) sum(is.na(long[[v]][long$.imp > 0])))
if (sum(n_left) > 0) { print(n_left[n_left > 0]); stop("Imputation left missing values") }
stopifnot(test || max(long$.imp) == 50, sum(long$.imp == 1) == 45268, sum(long$ih1[long$.imp == 1] == 1, na.rm = TRUE) == 700)
saveRDS(long, file.path(out, "imputed_long.RDS"))
cat("Saved:", file.path(out, "imputed_long.RDS"), "\n")
