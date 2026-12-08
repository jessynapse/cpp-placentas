# ==============================================================================
# 88-revision-helpers-v2.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision: helpers for Tasks 3 to 6 on the Task 3 imputations
# (87). Sources 77 (data prep, IPCW, Rubin's rules pooling, delta method).
# ==============================================================================

source(if (file.exists("scripts/77-revision-helpers.R")) "scripts/77-revision-helpers.R" else "77-revision-helpers.R")
suppressPackageStartupMessages(library(splines))

# Load a Task 3 imputation (87). Gestational age (ga) and birthweight (bw):
#   primary -> cleaned observed values (missing where cleaned or not recorded)
#   gabw    -> imputed values (ga, bw), with the observed copies in ga_obs, bw_obs
# ipw9 = primary weights: stabilised, on all 45,268 within each imputation,
# denominator both placental patterns + 9 covariates, numerator intercept only.
load_rev3 <- function(variant) {
  w <- readRDS(file.path(in_dir, "rev3", variant, "imputed_long.RDS"))
  raw <- read_sas(file.path(in_dir, "ncppbasa.sas7bdat"), col_select = c(MOMID, PREGID, CHILDID, C1092)) %>% mutate(C1092 = cn(C1092))
  all_imp <- w %>% filter(.imp > 0) %>%
    mutate(ih_obs = as.integer(!is.na(ih1) & exclusion == 0)) %>% prep() %>%
    left_join(raw, by = c("MOMID", "PREGID", "CHILDID")) %>%
    mutate(foetal = as.integer(exclusion == 1 & C1092 %in% c(1, 2, 3, 11, 12)),
           ga = as.numeric(gest_age), bw = as.numeric(birthweight),
           ga_obs = if (variant == "gabw") as.numeric(gest_age_obs) else ga,
           bw_obs = if (variant == "gabw") as.numeric(birthweight_obs) else bw) %>%
    split(.$.imp)
  rm(w); invisible(gc())
  stopifnot(length(all_imp) == 50, all(sapply(all_imp, nrow) == 45268), sum(all_imp[[1]]$foetal) == 729,
            sum(all_imp[[1]]$ih_obs) == 40700)
  if (variant == "gabw") stopifnot(!anyNA(all_imp[[1]]$ga), !anyNA(all_imp[[1]]$bw))
  all_imp <- lapply(all_imp, function(d) { d$ipw9 <- rw(d, red9); d })
  list(all = all_imp, ex = examined(all_imp))
}
examined <- function(all_imp) {
  ex <- lapply(all_imp, function(d) d %>% filter(!is.na(ih1), exclusion == 0) %>% arrange(MOMID))
  stopifnot(nrow(ex[[1]]) == 40700, sum(ex[[1]]$ih1) == 700, sum(ex[[1]]$ih2) == 930)
  ex
}

# Restricted cubic spline basis, 4 knots at the 5th, 35th, 65th and 95th
# percentiles (Harrell): natural cubic spline with 2 interior knots, linear
# beyond the outer knots. Returns 3 columns.
rcs4 <- function(x, prefix) {
  k <- quantile(x, c(.05, .35, .65, .95), names = FALSE)
  b <- ns(x, knots = k[2:3], Boundary.knots = k[c(1, 4)])
  setNames(as_tibble(unclass(b)[, 1:3]), paste0(prefix, 1:3))
}

# Weight summary among examined infants: pooled over the 50 imputations and the
# range of each statistic across imputations
wstats <- function(x) c(mean = mean(x), sd = sd(x), min = min(x), max = max(x),
                        p1 = q(x, .01), p5 = q(x, .05), p50 = q(x, .5), p95 = q(x, .95), p99 = q(x, .99),
                        n_gt5 = sum(x > 5), n_gt10 = sum(x > 10), n_gt20 = sum(x > 20))
q <- function(x, p) unname(quantile(x, p))
weight_summary <- function(ex, col, label) {
  per <- t(sapply(ex, function(d) wstats(d[[col]])))
  pooled <- wstats(unlist(lapply(ex, `[[`, col)))
  tibble(weights = label, statistic = names(pooled), pooled = pooled,
         per_imputation_min = apply(per, 2, min), per_imputation_max = apply(per, 2, max)) %>%
    mutate(note = ifelse(grepl("^n_gt", statistic), "pooled = total over 50 imputations of 40,700 infants; range = count per imputation", ""))
}
fmt_ws <- function(ws) ws %>% mutate(
  pooled = ifelse(grepl("^n_gt", statistic), fmt_n(pooled), sprintf("%.3f", pooled)),
  range_across_imputations = ifelse(grepl("^n_gt", statistic), sprintf("%s to %s", fmt_n(per_imputation_min), fmt_n(per_imputation_max)),
                                    sprintf("%.3f to %.3f", per_imputation_min, per_imputation_max))) %>%
  select(weights, statistic, pooled, range_across_imputations, note)
