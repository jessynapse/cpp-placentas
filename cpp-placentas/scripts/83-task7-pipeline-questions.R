# ==============================================================================
# 83-task7-pipeline-questions.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 7: questions answered from the code, with the
# numbers checked against the data (no new analysis).
#
#   Q1 Was imputation run in all 45,268 or only the 40,700?
#   Q2 How was the outcome handled in the imputation model for unexamined infants?
#   Q3 Percentage with at least one missing covariate (9 and 12 covariates),
#      in the 45,268 and the 40,700
#   Q4 How are multiple gestations identified and excluded? Does it match 933?
#
# Input:  data/analytic_sample_corrected.RDS (07), raw files as 07
# Output: revision-dec2026/task7_pipeline_questions.csv
# ==============================================================================

suppressPackageStartupMessages({ library(tidyverse); library(haven) })
proj <- if (basename(getwd()) == "scripts") ".." else "."
in_dir <- file.path(proj, "data"); rev_dir <- file.path(proj, "revision-dec2026")
clean_numeric <- function(x) { x <- as.character(x); x[x %in% c(".u", ".U", "u", "U")] <- NA; suppressWarnings(as.numeric(x)) }
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
pct <- function(k, n) sprintf("%.1f%% (%s/%s)", 100 * k / n, fmt_n(k), fmt_n(n))
ans <- list(); add <- function(q, item, value, source) ans[[length(ans) + 1]] <<- tibble(question = q, item, value, source)

# ---- Q1 and Q2: from the code of 49 -------------------------------------------
a <- readRDS(file.path(in_dir, "analytic_sample_corrected.RDS"))
ex <- !is.na(a$ih1) & a$exclusion == 0
add("Q1 Imputation sample", "Rows entering MICE", sprintf("All %s singleton pregnancies (examined and not examined)", fmt_n(nrow(a))),
    "49: df <- readRDS('analytic_sample_corrected.RDS'), df2 built from df with no row filter, df_mi <- df2 (line 30 onward)")
if (file.exists(file.path(in_dir, "imputed_long_m50y.RDS"))) {
  il <- readRDS(file.path(in_dir, "imputed_long_m50y.RDS"))
  add("Q1 Imputation sample", "Rows per imputation in imputed_long_m50y.RDS", fmt_n(sum(il$.imp == 1)), "49 output, rebuilt in this session")
  rm(il)
}
add("Q2 Outcome in the imputation model", "Variables", "ih1_mi (copy of ih1) and ih_obs (1 = examined at 12 months) are both in the MICE model",
    "49 lines 104-105 (vars_to_impute)")
add("Q2 Outcome in the imputation model", "Unexamined infants",
    sprintf("ih1_mi is missing for the %s unexamined infants, is imputed (logistic regression) and then discarded ('multiple imputation, then deletion', von Hippel 2007). ih_obs is fully observed and used as a predictor. The analysis keeps the original, unimputed ih1, so no outcome is imputed in any model.",
            fmt_n(sum(!ex))), "49 header and lines 120-125, 180-182 (select(-ih1_mi, -ih_obs))")

# ---- Q3: missing covariates ---------------------------------------------------
c9  <- c("age", "race", "educ", "income", "marital", "smoking", "parity", "infant_sex", "site")
c12 <- c(c9, "bmi", "dm", "chronic_htn")
anym <- function(v, rows) rowSums(is.na(as.data.frame(a)[rows, v])) > 0
for (s in list(list("9 covariates (primary)", c9), list("12 covariates (original)", c12))) {
  add("Q3 At least one missing covariate", paste(s[[1]], "in the 45,268"), pct(sum(anym(s[[2]], rep(TRUE, nrow(a)))), nrow(a)), "analytic_sample_corrected.RDS, observed data")
  add("Q3 At least one missing covariate", paste(s[[1]], "in the 40,700"), pct(sum(anym(s[[2]], ex)), sum(ex)), "analytic_sample_corrected.RDS, observed data")
}
for (v in c12) add("Q3 Missing by covariate", v, sprintf("45,268: %s | 40,700: %s", pct(sum(is.na(a[[v]])), nrow(a)), pct(sum(is.na(a[[v]][ex])), sum(ex))), "observed data")

# ---- Q4: multiple gestations, replaying 07 step by step -----------------------
ids <- c("MOMID", "PREGID", "CHILDID")
p1 <- read_sas(file.path(in_dir, "path1all.sas7bdat")); p2 <- read_sas(file.path(in_dir, "path2all.sas7bdat"))
n <- read_sas(file.path(in_dir, "ncppbasa.sas7bdat"), col_select = c(all_of(ids), C10, C9))
mvm <- read_csv(file.path(in_dir, "CPP_dataset_021226.csv"), show_col_types = FALSE) %>% rename(PREGID = NINDB_NUMBER) %>%
  group_by(PREGID) %>% slice_max(MVM_SCORE, n = 1, with_ties = FALSE) %>% ungroup() %>% select(PREGID, MVM_SCORE, AI_DI)
m <- p1 %>% select(all_of(ids)) %>% inner_join(p2 %>% select(all_of(ids)), by = ids) %>% inner_join(n, by = ids) %>% left_join(mvm, by = "PREGID")
total <- nrow(m)
dup <- m %>% group_by(PREGID) %>% filter(n() > 1) %>% pull(PREGID) %>% unique()
m <- m %>% mutate(dup_pregid = PREGID %in% dup, c10 = clean_numeric(C10),
                  multiple_07 = dup_pregid | is.na(c10) | c10 != 1)
add("Q4 Multiple gestations", "Offspring with a placental record (path1 and path2 and ncppbasa)", fmt_n(total), "07 inner joins")
add("Q4 Multiple gestations", "Rule in 07", "Excluded if the pregnancy ID appears more than once after the merge (co-twins both with a record) OR plurality C10 is not 1 (catches a twin whose co-twin has no record). C10 missing also fails C10 == 1.",
    "07 lines 117-131")
add("Q4 Multiple gestations", "Duplicate pregnancy ID", pct(sum(m$dup_pregid), total), "07 twin_pregids")
add("Q4 Multiple gestations", "Not duplicated, but C10 is 2 to 4", pct(sum(!m$dup_pregid & !is.na(m$c10) & m$c10 != 1), total), "C10")
add("Q4 Multiple gestations", "Not duplicated, C10 missing", pct(sum(!m$dup_pregid & is.na(m$c10)), total), "C10")
add("Q4 Multiple gestations", "Total excluded as multiple gestations", pct(sum(m$multiple_07), total),
    if (sum(m$multiple_07) == 933) "Matches the 933 in the manuscript" else "Does NOT match 933")
add("Q4 Multiple gestations", "Duplicate pregnancy IDs whose C10 is 1", fmt_n(sum(m$dup_pregid & m$c10 %in% 1)), "should be 0 if C10 is consistent")
s <- m %>% filter(!multiple_07)
add("Q4 Multiple gestations", "Remaining singletons", fmt_n(nrow(s)), "")
add("Q4 Missing exposure", "Missing MVM or AI among singletons", pct(sum(is.na(s$MVM_SCORE) | is.na(s$AI_DI)), nrow(s)),
    sprintf("missing MVM %s, missing AI only %s, leaving %s", fmt_n(sum(is.na(s$MVM_SCORE))),
            fmt_n(sum(!is.na(s$MVM_SCORE) & is.na(s$AI_DI))), fmt_n(sum(!is.na(s$MVM_SCORE) & !is.na(s$AI_DI)))))
add("Q4 Order in 07", "Note", "07 removes duplicates, missing MVM and C10 != 1 in one filter, then missing AI. The manuscript reports multiples first (933 of 47,090) and missing exposure second (889 of 46,157).", "07 lines 120-132")

out <- bind_rows(ans)
write_csv(out, file.path(rev_dir, "task7_pipeline_questions.csv"))
print(out %>% select(question, item, value), n = Inf, width = Inf)
cat("\nDone\n")
