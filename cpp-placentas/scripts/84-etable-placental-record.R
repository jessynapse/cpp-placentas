# ==============================================================================
# 84-etable-placental-record.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision, Task 7: new eTable (Enrique's shell), offspring with and
# without a placental pathology record, all 59,391 offspring.
#
# Placental record: child in both path1all and path2all (the inner joins 07
# starts from). Rows and definitions:
#   study site (SITE), year of delivery (C1103, two-year groups), maternal age
#   (C31), race and ethnicity, education, income, marital status, smoking,
#   parity (all as 07), male infant (C554), multiple gestation (C10 2 to 4),
#   pregnancy outcome (foetal death = C1092 codes 1, 2, 3, 11, 12, as 69),
#   preterm birth and birthweight (birthweight under 300 g or over 6,000 g and
#   implausible gestational age set to missing, 75 rule), examined at 12
#   months and definite IH among examined infants (07: exclusion from C1092,
#   IH from C983, suspect counted as no IH; C1092 missing = examination
#   status missing). Extra rows: RR of definite IH, no record vs record, crude
#   and adjusted for study site (Poisson, robust standard errors).
# Level percentages are among offspring with observed values. Missing rows are
# a percentage of the column total. SMD: pooled SD for continuous variables,
# Yang and Dalton (2012) for categorical variables, missing values excluded.
#
# Input:  data/ncppbasa.sas7bdat, data/path1all.sas7bdat, data/path2all.sas7bdat
# Output: revision-dec2026/task7_placental_record.csv
# ==============================================================================

suppressPackageStartupMessages({ library(tidyverse); library(haven) })
proj <- if (basename(getwd()) == "scripts") ".." else "."
in_dir <- file.path(proj, "data"); rev_dir <- file.path(proj, "revision-dec2026")
dir.create(rev_dir, showWarnings = FALSE)
cnum <- function(x) { x <- as.character(x); x[x %in% c(".u", ".U", "u", "U")] <- NA; suppressWarnings(as.numeric(x)) }
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
np <- function(k, n) { p <- 100 * k / n; sprintf("%s (%s)", fmt_n(k), ifelse(k > 0 & p < 0.05, "<0.1", sprintf("%.1f", p))) }

ids <- c("MOMID", "PREGID", "CHILDID")
p1 <- read_sas(file.path(in_dir, "path1all.sas7bdat"), col_select = all_of(ids))
p2 <- read_sas(file.path(in_dir, "path2all.sas7bdat"), col_select = all_of(ids))
rec <- inner_join(distinct(p1), distinct(p2), by = ids) %>% mutate(record = 1L)
d <- read_sas(file.path(in_dir, "ncppbasa.sas7bdat"),
              col_select = c(all_of(ids), SITE, C1103, C31, C52, C50, C10, C275, C272, C36, C554, C303, C1092, C983, C1095, C1101)) %>%
  left_join(rec, by = ids) %>% mutate(record = coalesce(record, 0L))
stopifnot(nrow(d) == 59391, sum(d$record) == 47090)

site_names <- c("5" = "Boston", "10" = "Buffalo", "15" = "New Orleans", "31" = "New York (Columbia)",
                "37" = "Baltimore", "45" = "Virginia", "50" = "Minnesota", "55" = "New York Medical College",
                "60" = "Oregon", "66" = "Pennsylvania", "71" = "Providence", "82" = "Tennessee")
yr <- as.integer(format(d$C1103, "%Y"))
cat("Years of delivery:\n"); print(table(yr, useNA = "ifany"))
d <- d %>% mutate(
  site = factor(site_names[as.character(SITE)], unname(site_names)),
  year = factor(case_when(yr %in% 1959:1960 ~ "1959-1960", yr %in% 1961:1962 ~ "1961-1962", yr %in% 1963:1964 ~ "1963-1964",
                          yr %in% 1965:1966 ~ "1965-1966", !is.na(yr) ~ "Other"),
                c("1959-1960", "1961-1962", "1963-1964", "1965-1966", "Other")),
  age = cnum(C31),
  race = factor(case_when(cnum(C303) == 3 ~ 8, TRUE ~ cnum(C303)), c(1, 2, 4, 8), c("White", "Black", "Puerto Rican", "Other")),
  educ = factor(case_when(cnum(C272) %in% 0:2 ~ 0, cnum(C272) == 3 ~ 1, cnum(C272) == 4 ~ 2, cnum(C272) %in% 5:6 ~ 3), 0:3,
                c("Less than high school", "Some high school", "High school graduate", "Some college or more")),
  income = factor(cnum(C275), 1:7, c("<=$1,999", "$2,000-$3,999", "$4,000-$5,999", "$6,000-$7,999", "$8,000-$9,999",
                                      "$10,000-$14,999", ">=$15,000")),
  marital = factor(case_when(cnum(C36) %in% c(2, 3) ~ 0, cnum(C36) == 1 ~ 1, cnum(C36) %in% c(4, 5, 6) ~ 2), 0:2,
                   c("Married or common law", "Single", "Widowed, divorced, or separated")),
  smoking = factor(case_when(cnum(C52) == 0 ~ 0, cnum(C52) >= 1 & cnum(C52) <= 19 ~ 1, cnum(C52) >= 20 ~ 2), 0:2,
                   c("Non-smoker", "1-19 cigarettes/day", ">=20 cigarettes/day")),
  parity = factor(pmin(case_when(na_tag(C50) == "p" ~ 0, na_tag(C50) == "u" ~ NA_real_, is.na(C50) ~ NA_real_, TRUE ~ as.numeric(C50)), 4),
                  0:4, c("0", "1", "2", "3", ">=4")),
  male = factor(case_when(cnum(C554) == 1 ~ "Yes", cnum(C554) == 2 ~ "No"), c("No", "Yes")),
  multiple = factor(case_when(cnum(C10) == 1 ~ "No", cnum(C10) %in% 2:4 ~ "Yes"), c("No", "Yes")),
  outcome = factor(case_when(cnum(C1092) %in% c(1, 2, 3, 11, 12) ~ "Foetal death", !is.na(cnum(C1092)) ~ "Live birth"),
                   c("Live birth", "Foetal death")),
  exclusion = ifelse(cnum(C1092) == 0 | (cnum(C1092) >= 51 & cnum(C1092) <= 58), 0, 1),
  ih_raw = cnum(C983),
  ih1 = case_when(exclusion == 1 ~ NA_real_, ih_raw == 2 ~ 0, TRUE ~ ih_raw),
  examined = factor(case_when(is.na(exclusion) ~ NA_character_, !is.na(ih1) & exclusion == 0 ~ "Yes", TRUE ~ "No"), c("No", "Yes")),
  ih_ex = factor(ifelse(examined == "Yes", ifelse(ih1 == 1, "Yes", "No"), NA), c("No", "Yes")),
  bw = { b <- cnum(C1095); ifelse(!is.na(b) & (b < 300 | b > 6000), NA, b) },
  ga = { g <- cnum(C1101)
         bad <- !is.na(g) & (g > 44 | (g < 20 & ((!is.na(bw) & bw >= 500) | exclusion %in% 0)) |
                             (g >= 20 & g <= 44 & !is.na(bw) & ((g < 28 & bw > 2500) | (g >= 37 & bw < 1000))))
         ifelse(bad, NA, g) },
  preterm = factor(ifelse(is.na(ga), NA, ifelse(ga < 37, "Yes", "No")), c("No", "Yes")))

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
rows <- list(); add <- function(c, a, b, s = "") rows[[length(rows) + 1]] <<- tibble(Characteristic = c,
  `Placental Record (n = 47,090)` = a, `No Placental Record (n = 12,301)` = b, SMD = s)
miss <- function(v, base1 = nrow(g1), base0 = nrow(g0), x1 = g1[[v]], x0 = g0[[v]]) {
  k1 <- sum(is.na(x1)); k0 <- sum(is.na(x0))
  if (k1 + k0 > 0) add("   Missing", np(k1, base1), np(k0, base0))
}
cat_block <- function(lab, v, levels_shown = levels(d[[v]])) {
  add(lab, "", "", sprintf("%.2f", smd_cat(g1[[v]], g0[[v]])))
  for (l in levels_shown) if (sum(d[[v]] == l, na.rm = TRUE) > 0)
    add(paste0("   ", l), np(sum(g1[[v]] == l, na.rm = TRUE), sum(!is.na(g1[[v]]))), np(sum(g0[[v]] == l, na.rm = TRUE), sum(!is.na(g0[[v]]))))
  miss(v)
}
bin_row <- function(lab, v, x1 = g1[[v]], x0 = g0[[v]], miss_base = TRUE) {
  add(lab, np(sum(x1 == "Yes", na.rm = TRUE), sum(!is.na(x1))), np(sum(x0 == "Yes", na.rm = TRUE), sum(!is.na(x0))),
      sprintf("%.2f", smd_cat(x1, x0)))
  if (miss_base) miss(v)
}
cont_row <- function(lab, v, dg = 0) {
  q <- function(x) { z <- quantile(x, c(.5, .25, .75), na.rm = TRUE); f <- function(a) formatC(a, format = "f", digits = dg, big.mark = ",")
                     sprintf("%s (%s-%s)", f(z[1]), f(z[2]), f(z[3])) }
  add(lab, q(g1[[v]]), q(g0[[v]]), sprintf("%.2f", smd_cont(g1[[v]], g0[[v]]))); miss(v)
}

cat_block("Study site", "site")
cat_block("Year of delivery", "year")
cont_row("Maternal age, years, median (IQR)", "age")
cat_block("Race and ethnicity", "race")
cat_block("Education", "educ")
cat_block("Annual family income", "income")
cat_block("Marital status", "marital")
cat_block("Smoking", "smoking")
cat_block("Parity", "parity")
bin_row("Male infant", "male")
bin_row("Multiple gestation", "multiple")
cat_block("Pregnancy outcome", "outcome", c("Foetal death", "Live birth"))
bin_row("Preterm birth (under 37 weeks)", "preterm")
cont_row("Birthweight, g, median (IQR)", "bw")
bin_row("Examined at 12 months", "examined")
ex1 <- g1$ih_ex[g1$examined %in% "Yes"]; ex0 <- g0$ih_ex[g0$examined %in% "Yes"]
bin_row("Definite IH among examined infants", "ih_ex", ex1, ex0, miss_base = FALSE)

# IH, no record vs record, among examined infants: crude and site-adjusted RR (Poisson, robust SE)
ie <- d %>% filter(examined %in% "Yes") %>% mutate(norec = 1L - record, ih = as.integer(ih_ex == "Yes"))
rr_fit <- function(f) { m <- glm(f, data = ie, family = poisson(link = "log"))
  b <- coef(m)[["norec"]]; X <- model.matrix(m); r <- ie$ih - fitted(m)
  B <- solve(crossprod(X * sqrt(fitted(m)))); V <- B %*% crossprod(X * r) %*% B
  se <- sqrt(V["norec", "norec"]); sprintf("%.2f (%.2f, %.2f)", exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se)) }
add("Definite IH, no record vs record, RR (95% CI), crude", rr_fit(ih ~ norec), "", "")
add("Definite IH, no record vs record, RR (95% CI), adjusted for study site", rr_fit(ih ~ norec + site), "", "")
tab <- bind_rows(rows)
write_csv(tab, file.path(rev_dir, "task7_placental_record.csv"))
print(tab, n = Inf, width = Inf)
cat("\nC1092 missing:", sum(is.na(cnum(d$C1092))), " | exclusion missing:", sum(is.na(d$exclusion)), "\n")
cat("Done\n")
