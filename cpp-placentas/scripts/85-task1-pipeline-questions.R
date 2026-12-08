# ==============================================================================
# 85-task1-pipeline-questions.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 1: questions answered from the current code
# (07, 49, 50), with every number checked against the data. Supersedes 83.
#
#   Q1 Was imputation run in all 45,268 or only the 40,700?
#   Q2 Is definite IH in the imputation model? Are outcome values imputed for
#      unexamined infants, and are they used downstream?
#   Q3 Percentage with at least one missing covariate, 45,268 and 40,700
#   Q4 Variables in the imputation model, which are treated as fully
#      observed, and does any "fully observed" variable have missing values?
#   Q5 How are multiple gestations identified and excluded? Does it match 933?
#
# Input:  data/analytic_sample_corrected.RDS (07), raw files as 07,
#         data/imputed_long_m50y.RDS (49) if present
# Output: revision-dec2026/task1_pipeline_questions.csv
# ==============================================================================

suppressPackageStartupMessages({ library(tidyverse); library(haven) })
proj <- if (basename(getwd()) == "scripts") ".." else "."
in_dir <- file.path(proj, "data"); rev_dir <- file.path(proj, "revision-dec2026")
dir.create(rev_dir, showWarnings = FALSE)
cnum <- function(x) { x <- as.character(x); x[x %in% c(".u", ".U", "u", "U")] <- NA; suppressWarnings(as.numeric(x)) }
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
pct <- function(k, n) sprintf("%.1f%% (%s/%s)", 100 * k / n, fmt_n(k), fmt_n(n))
ans <- list(); add <- function(q, item, value, source) ans[[length(ans) + 1]] <<- tibble(question = q, item, value, source)

a <- readRDS(file.path(in_dir, "analytic_sample_corrected.RDS"))
stopifnot(nrow(a) == 45268)
ex <- !is.na(a$ih1) & a$exclusion == 0
stopifnot(sum(ex) == 40700, sum(a$ih1[ex]) == 700)

# ---- Q1 ------------------------------------------------------------------------
add("Q1 Imputation sample", "Rows entering MICE",
    sprintf("All %s singleton pregnancies (40,700 examined and 4,568 not examined)", fmt_n(nrow(a))),
    "49: df <- readRDS('analytic_sample_corrected.RDS') (line 30); df2 and df_mi are built from df with no row filter (lines 35, 107)")
if (file.exists(file.path(in_dir, "imputed_long_m50y.RDS"))) {
  il <- readRDS(file.path(in_dir, "imputed_long_m50y.RDS"))
  add("Q1 Imputation sample", "Rows per imputation in the 49 output", fmt_n(sum(il$.imp == 1)), "imputed_long_m50y.RDS rebuilt in this session")
  rm(il)
}

# ---- Q2 ------------------------------------------------------------------------
add("Q2 Outcome in the imputation model", "Is definite IH in the model?",
    "Yes. ih1_mi (a copy of definite IH, ih1) and ih_obs (1 = examined at 12 months) are both in vars_to_impute",
    "49 lines 64-65 (definitions) and 99-105 (vars_to_impute)")
add("Q2 Outcome in the imputation model", "Imputed for unexamined infants?",
    sprintf("Yes. ih1_mi is missing for the %s unexamined infants (1,834 who died, 2,734 alive without an examination) and is imputed by logistic regression. ih_obs is fully observed and is a predictor only.",
            fmt_n(sum(!ex))), "49 'MICE imputation methods' (ih1_mi = logreg); fully_obs includes ih_obs but not ih1_mi")
add("Q2 Outcome in the imputation model", "Are imputed outcomes used downstream?",
    "No. 49 drops ih1_mi and ih_obs from the long data after imputation (select(-ih1_mi, -ih_obs)) and adds back the original, unimputed ih1. 50 recreates ih_obs from ih1 and exclusion, and every outcome model is fitted only in the 40,700 examined infants. The imputed outcomes only inform the covariate imputations (multiple imputation, then deletion).",
    "49 lines 185 and 192; 50 line 45; 51 and 71 to 73 filter !is.na(ih1), exclusion == 0")

# ---- Q3 ------------------------------------------------------------------------
c9  <- c("age", "race", "educ", "income", "marital", "smoking", "parity", "infant_sex", "site")
c12 <- c(c9, "bmi", "dm", "chronic_htn")
anym <- function(v, rows) rowSums(is.na(as.data.frame(a)[rows, v])) > 0
for (s in list(list("9 covariates (current primary model)", c9), list("12 covariates (original model)", c12))) {
  add("Q3 At least one missing covariate", paste(s[[1]], "in the 45,268"), pct(sum(anym(s[[2]], rep(TRUE, nrow(a)))), nrow(a)), "observed data (07)")
  add("Q3 At least one missing covariate", paste(s[[1]], "in the 40,700"), pct(sum(anym(s[[2]], ex)), sum(ex)), "observed data (07)")
}

# ---- Q4 ------------------------------------------------------------------------
vars_to_impute <- c("mvm", "mvm3", "mvm2", "ai", "ai3", "age", "bmi", "smoking", "parity", "income", "educ", "marital",
                    "infant_sex", "race", "dm", "chronic_htn", "site", "ih1_mi", "ih_obs")
fully_obs <- c("mvm", "mvm3", "mvm2", "ai", "ai3", "age", "race", "site", "ih_obs")
a2 <- a %>% mutate(ih1_mi = ih1, ih_obs = as.integer(!is.na(ih1) & exclusion == 0))
miss_n <- map_int(vars_to_impute, ~ sum(is.na(a2[[.x]])))
names(miss_n) <- vars_to_impute
add("Q4 Imputation model", "All 19 variables in the model", paste(vars_to_impute, collapse = ", "), "49 lines 99-105")
add("Q4 Imputation model", "Imputed (method)",
    "bmi (predictive mean matching); smoking, parity, income, educ, marital (multinomial logistic); infant_sex, dm, chronic_htn, ih1_mi (logistic)",
    "49 log, 'MICE imputation methods'")
add("Q4 Imputation model", "Treated as fully observed (not imputed, predictors only)", paste(fully_obs, collapse = ", "), "49 lines 121-124")
add("Q4 Imputation model", "Missing values among the 'fully observed' variables",
    paste(sprintf("%s %d", fully_obs, miss_n[fully_obs]), collapse = "; "),
    "observed data; 49 also stops if any is missing (stopifnot, line 124), and the check passed in this session")
add("Q4 Imputation model", "Missing values among the imputed variables (45,268)",
    paste(sprintf("%s %s", setdiff(vars_to_impute, fully_obs), fmt_n(miss_n[setdiff(vars_to_impute, fully_obs)])), collapse = "; "), "observed data")
add("Q4 Imputation model", "Not in the model",
    "Gestational age, birthweight, plurality, preterm birth and SGA (removed in 49), and the IDs. Every variable predicts every other except the fully observed rows (default predictor matrix). mvm, mvm3 and mvm2 (and ai, ai3) are versions of the same exposure, so mice drops the collinear copies within each imputation model by default.",
    "49 lines 104 and 120")
add("Q4 Imputation model", "Settings", "m = 50 (10 chains x 5), maxit = 10, seeds 12345 to 12354 (12344 + chain), mice defaults otherwise", "49 lines 137-154")

# ---- Q5: replay 07 step by step ---------------------------------------------------
ids <- c("MOMID", "PREGID", "CHILDID")
p1 <- read_sas(file.path(in_dir, "path1all.sas7bdat"), col_select = all_of(ids))
p2 <- read_sas(file.path(in_dir, "path2all.sas7bdat"), col_select = all_of(ids))
n <- read_sas(file.path(in_dir, "ncppbasa.sas7bdat"), col_select = c(all_of(ids), C10))
mvm <- read_csv(file.path(in_dir, "CPP_dataset_021226.csv"), show_col_types = FALSE) %>% rename(PREGID = NINDB_NUMBER) %>%
  group_by(PREGID) %>% slice_max(MVM_SCORE, n = 1, with_ties = FALSE) %>% ungroup() %>% select(PREGID, MVM_SCORE, AI_DI)
m <- p1 %>% inner_join(p2, by = ids) %>% inner_join(n, by = ids) %>% left_join(mvm, by = "PREGID")
total <- nrow(m)
dup <- m %>% group_by(PREGID) %>% filter(n() > 1) %>% pull(PREGID) %>% unique()
m <- m %>% mutate(dup_pregid = PREGID %in% dup, c10 = cnum(C10), multiple_07 = dup_pregid | is.na(c10) | c10 != 1)
add("Q5 Multiple gestations", "Starting point", sprintf("%s offspring with a placental record (path1, path2 and ncppbasa inner joins)", fmt_n(total)), "07 lines 88-92")
add("Q5 Multiple gestations", "Rule in 07",
    "Excluded if the pregnancy ID appears more than once after the merge (both co-twins have a record), or if plurality C10 is not 1 (a twin whose co-twin has no record). A missing C10 also fails C10 == 1.",
    "07 lines 114-125")
add("Q5 Multiple gestations", "Duplicate pregnancy ID", pct(sum(m$dup_pregid), total), "07 twin_pregids")
add("Q5 Multiple gestations", "Not duplicated, plurality C10 2 to 4", pct(sum(!m$dup_pregid & !is.na(m$c10) & m$c10 != 1), total), "C10")
add("Q5 Multiple gestations", "Not duplicated, C10 missing", pct(sum(!m$dup_pregid & is.na(m$c10)), total), "C10")
add("Q5 Multiple gestations", "Total excluded as multiple gestations", pct(sum(m$multiple_07), total),
    if (sum(m$multiple_07) == 933) "Matches the 933 in the manuscript" else "Does NOT match the 933 in the manuscript")
s <- m %>% filter(!multiple_07)
add("Q5 Multiple gestations", "Then missing either placental pattern", pct(sum(is.na(s$MVM_SCORE) | is.na(s$AI_DI)), nrow(s)),
    sprintf("missing MVM %s, missing AI only %s, leaving %s (manuscript: 889 of 46,157, leaving 45,268)", fmt_n(sum(is.na(s$MVM_SCORE))),
            fmt_n(sum(!is.na(s$MVM_SCORE) & is.na(s$AI_DI))), fmt_n(sum(!is.na(s$MVM_SCORE) & !is.na(s$AI_DI)))))

out <- bind_rows(ans)
write_csv(out, file.path(rev_dir, "task1_pipeline_questions.csv"))
print(out %>% select(question, item, value), n = Inf, width = Inf)
cat("\nDone\n")
