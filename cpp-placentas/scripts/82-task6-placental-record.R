# ==============================================================================
# 82-task6-placental-record.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 6: offspring with and without a placental record
#
# All 59,391 offspring in ncppbasa. A placental pathology record means the
# child (MOMID, PREGID, CHILDID) is in both path1all and path2all, the same
# inner joins 07 uses to start the cohort. Compared on study site, year of
# registration (C297), maternal covariates derived exactly as in 07,
# pre-pregnancy diabetes and chronic hypertension (as 07), infant sex,
# multiple birth (C10) and foetal death (C1092 codes 1, 2, 3, 11, 12, as 69).
# Standardised mean differences: continuous (pooled SD) and Yang and Dalton
# (2012) for categorical variables, missing values excluded.
#
# Input:  data/ncppbasa.sas7bdat, data/path1all.sas7bdat, data/path2all.sas7bdat,
#         data/cpp_diabetes_20231026.sas7bdat, data/cpp_htn_20231031.sas7bdat
# Output: revision-dec2026/task6_placental_record.csv
# ==============================================================================

suppressPackageStartupMessages({ library(tidyverse); library(haven) })
proj <- if (basename(getwd()) == "scripts") ".." else "."
in_dir <- file.path(proj, "data"); rev_dir <- file.path(proj, "revision-dec2026")
dir.create(rev_dir, showWarnings = FALSE)
clean_numeric <- function(x) { x <- as.character(x); x[x %in% c(".u", ".U", "u", "U")] <- NA; suppressWarnings(as.numeric(x)) }
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
np <- function(k, n) { p <- 100 * k / n; sprintf("%s (%s)", fmt_n(k), ifelse(k > 0 & p < 0.05, "<0.1", sprintf("%.1f", p))) }

ids <- c("MOMID", "PREGID", "CHILDID")
p1 <- read_sas(file.path(in_dir, "path1all.sas7bdat"), col_select = all_of(ids))
p2 <- read_sas(file.path(in_dir, "path2all.sas7bdat"), col_select = all_of(ids))
rec <- inner_join(distinct(p1), distinct(p2), by = ids) %>% mutate(record = 1L)
n <- read_sas(file.path(in_dir, "ncppbasa.sas7bdat"),
              col_select = c(all_of(ids), SITE, C297, C31, C81, C83, C52, C50, C10, C275, C272, C36, C554, C303, C1092))
dm  <- read_sas(file.path(in_dir, "cpp_diabetes_20231026.sas7bdat")) %>% select(MOMID, PREGID, DM) %>% distinct(MOMID, PREGID, .keep_all = TRUE)
htn <- read_sas(file.path(in_dir, "cpp_htn_20231031.sas7bdat")) %>% select(MOMID, PREGID, HTN_PREG) %>%
  distinct(MOMID, PREGID, .keep_all = TRUE) %>%
  mutate(chronic_htn = if_else(is.na(HTN_PREG), NA_integer_, as.integer(HTN_PREG %in% c(1, 4))))
d <- n %>% left_join(rec, by = ids) %>% left_join(dm, by = c("MOMID", "PREGID")) %>% left_join(htn, by = c("MOMID", "PREGID")) %>%
  mutate(record = coalesce(record, 0L))
stopifnot(nrow(d) == 59391)
cat("With a placental record:", sum(d$record), "of", nrow(d), "\n")

d <- d %>% mutate(
  site = factor(as.character(SITE), levels = c("5", "10", "15", "31", "37", "45", "50", "55", "60", "66", "71", "82")),
  year = factor(format(C297, "%Y")),
  age  = clean_numeric(C31),
  bmi  = ifelse(clean_numeric(C81) * 0.0254 > 0, (clean_numeric(C83) * 0.453592) / (clean_numeric(C81) * 0.0254)^2, NA),
  smoking = factor(case_when(clean_numeric(C52) == 0 ~ "Non-smoker", clean_numeric(C52) >= 1 & clean_numeric(C52) <= 19 ~ "1-19/day",
                             clean_numeric(C52) >= 20 ~ "20+/day"), c("Non-smoker", "1-19/day", "20+/day")),
  parity = factor(pmin(case_when(na_tag(C50) == "p" ~ 0, na_tag(C50) == "u" ~ NA_real_, is.na(C50) ~ NA_real_, TRUE ~ as.numeric(C50)), 4),
                  0:4, c("0", "1", "2", "3", "4+")),
  income = factor(clean_numeric(C275), 1:7, c("<=$1,999", "$2,000-$3,999", "$4,000-$5,999", "$6,000-$7,999", "$8,000-$9,999",
                                              "$10,000-$14,999", ">=$15,000")),
  educ = factor(case_when(clean_numeric(C272) %in% 0:2 ~ 0, clean_numeric(C272) == 3 ~ 1, clean_numeric(C272) == 4 ~ 2,
                          clean_numeric(C272) %in% 5:6 ~ 3), 0:3, c("<HS", "Some HS", "HS grad", "College+")),
  marital = factor(case_when(clean_numeric(C36) %in% c(2, 3) ~ 0, clean_numeric(C36) == 1 ~ 1, clean_numeric(C36) %in% c(4, 5, 6) ~ 2),
                   0:2, c("Married/CL", "Single", "Wid/Div/Sep")),
  race = factor(case_when(clean_numeric(C303) == 3 ~ 8, TRUE ~ clean_numeric(C303)), c(1, 2, 4, 8), c("White", "Black", "Puerto Rican", "Other")),
  infant_sex = factor(case_when(clean_numeric(C554) == 1 ~ "Male", clean_numeric(C554) == 2 ~ "Female"), c("Female", "Male")),
  dm = factor(DM, 0:1, c("No", "Yes")),
  chronic_htn = factor(chronic_htn, 0:1, c("No", "Yes")),
  multiple = factor(case_when(clean_numeric(C10) == 1 ~ "No", clean_numeric(C10) %in% 2:4 ~ "Yes"), c("No", "Yes")),
  foetal_death = factor(if_else(clean_numeric(C1092) %in% c(1, 2, 3, 11, 12), "Yes", "No"), c("No", "Yes")))

smd_cont <- function(x1, x2) abs(mean(x1, na.rm = TRUE) - mean(x2, na.rm = TRUE)) / sqrt((var(x1, na.rm = TRUE) + var(x2, na.rm = TRUE)) / 2)
smd_cat <- function(x1, x2) {
  lv <- levels(x1)
  p1 <- prop.table(table(factor(x1[!is.na(x1)], lv))); p2 <- prop.table(table(factor(x2[!is.na(x2)], lv)))
  keep <- (p1 + p2) > 0; p1 <- p1[keep]; p2 <- p2[keep]
  if (length(p1) == 2) { a <- p1[2]; b <- p2[2]; return(as.numeric(abs(a - b) / sqrt((a * (1 - a) + b * (1 - b)) / 2))) }
  dd <- (p1 - p2)[-1]; q1 <- p1[-1]; q2 <- p2[-1]
  S <- (-(outer(q1, q1) + outer(q2, q2)) / 2); diag(S) <- (q1 * (1 - q1) + q2 * (1 - q2)) / 2
  as.numeric(sqrt(t(dd) %*% solve(S) %*% dd))
}
g1 <- d[d$record == 1, ]; g0 <- d[d$record == 0, ]
out <- list(tibble(Characteristic = "n", Level = "", `With placental record` = fmt_n(nrow(g1)), `Without placental record` = fmt_n(nrow(g0)), SMD = ""))
add_cont <- function(var, lab, dg = 1) {
  q <- function(x) { v <- quantile(x, c(.5, .25, .75), na.rm = TRUE); sprintf(paste0("%.", dg, "f (%.", dg, "f, %.", dg, "f)"), v[1], v[2], v[3]) }
  out[[length(out) + 1]] <<- tibble(Characteristic = lab, Level = "Median (IQR)", `With placental record` = q(g1[[var]]),
                                    `Without placental record` = q(g0[[var]]), SMD = sprintf("%.2f", smd_cont(g1[[var]], g0[[var]])))
  add_miss(var, lab)
}
add_miss <- function(var, lab) {
  k1 <- sum(is.na(g1[[var]])); k0 <- sum(is.na(g0[[var]]))
  if (k1 + k0 > 0) out[[length(out) + 1]] <<- tibble(Characteristic = lab, Level = "Missing", `With placental record` = np(k1, nrow(g1)),
                                                     `Without placental record` = np(k0, nrow(g0)), SMD = "")
}
add_cat <- function(var, lab) {
  s <- sprintf("%.2f", smd_cat(g1[[var]], g0[[var]]))
  lv <- levels(d[[var]])
  for (i in seq_along(lv)) {
    k1 <- sum(g1[[var]] == lv[i], na.rm = TRUE); k0 <- sum(g0[[var]] == lv[i], na.rm = TRUE)
    out[[length(out) + 1]] <<- tibble(Characteristic = lab, Level = lv[i], `With placental record` = np(k1, sum(!is.na(g1[[var]]))),
                                      `Without placental record` = np(k0, sum(!is.na(g0[[var]]))), SMD = if (i == 1) s else "")
  }
  add_miss(var, lab)
}
add_cat("site", "Study site"); add_cat("year", "Year of registration")
add_cont("age", "Maternal age, years", 0); add_cat("race", "Race and ethnicity"); add_cat("educ", "Education")
add_cat("income", "Annual family income"); add_cat("marital", "Marital status"); add_cat("smoking", "Smoking")
add_cat("parity", "Parity"); add_cont("bmi", "Pre-pregnancy BMI, kg/m2", 1); add_cat("dm", "Pre-pregnancy diabetes")
add_cat("chronic_htn", "Chronic hypertension"); add_cat("infant_sex", "Infant sex"); add_cat("multiple", "Multiple birth")
add_cat("foetal_death", "Foetal death")
tab <- bind_rows(out)
write_csv(tab, file.path(rev_dir, "task6_placental_record.csv"))
print(tab %>% filter(SMD != "" | Characteristic == "n"), n = Inf, width = Inf)
cat("\nDone\n")
