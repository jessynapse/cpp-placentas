# ==============================================================================
# 77-revision-helpers.R
# CPP Placental Pathology -> Infantile Haemangioma
# December 2026 revision: shared functions, sourced by 78 to 81.
#
# Primary analysis (manuscript v6.6): 40,700 examined infants, 700 definite IH,
# four-level placental injury pattern (neither = reference), modified Poisson
# GEE, exchangeable correlation, clustered on MOMID, 9 covariates (maternal
# age, race and ethnicity, education, income, marital status, smoking, parity,
# infant sex, study site), 50 imputations (49), Rubin's rules with the pooled
# covariance, stabilised IPCW re-estimated within each imputation on all
# 45,268 from both placental patterns plus the 9 covariates (as 71 to 73).
# Data prep, weights and pooling are copied from 71 to 73.
# ==============================================================================

suppressPackageStartupMessages({ library(tidyverse); library(geepack); library(parallel); library(haven) })

proj    <- if (basename(getwd()) == "scripts") ".." else "."
in_dir  <- file.path(proj, "data")
rev_dir <- file.path(proj, "revision-dec2026")
dir.create(rev_dir, showWarnings = FALSE)
n_cores <- min(4, detectCores())
fmt_n <- function(x) formatC(round(as.numeric(x)), big.mark = ",", format = "d")  # integer counts, no stray decimals
pct   <- function(k, n) sprintf("%.1f%% (%s/%s)", 100 * k / n, fmt_n(k), fmt_n(n))
f2    <- function(r, l, u) sprintf("%.2f (%.2f, %.2f)", r, l, u)
fx    <- function(x) f2(x[[1]], x[[2]], x[[3]])
cn    <- function(x) { x <- as.character(x); x[x %in% c(".u", ".U", "u", "U")] <- NA; suppressWarnings(as.numeric(x)) }

red9 <- c("age", "race", "educ", "income", "marital", "smoking", "parity", "infant_sex", "site")
jt <- c(`Maternal vascular malperfusion only` = "jointMVM only", `Acute inflammation only` = "jointAI only",
        Both = "jointBoth MVM and AI")

prep <- function(d) d %>% mutate(
  smoking = factor(as.character(smoking), levels = c("Non-smoker", "1-19/day", "20+/day")),
  parity  = factor(as.character(parity),  levels = c("0", "1", "2", "3", "4+")),
  income  = factor(as.character(income),
                   levels = c("$4,000-$5,999", "<=$1,999", "$2,000-$3,999", "$6,000-$7,999",
                              "$8,000-$9,999", "$10,000-$14,999", ">=$15,000")),
  educ    = factor(as.character(educ),    levels = c("<HS", "Some HS", "HS grad", "College+")),
  marital = factor(as.character(marital), levels = c("Married/CL", "Single", "Wid/Div/Sep")),
  race    = factor(as.character(race),    levels = c("White", "Black", "Puerto Rican", "Other")),
  site    = factor(as.character(site),
                   levels = c("5", "10", "15", "31", "37", "45", "50", "55", "60", "66", "71", "82")),
  mvm2n   = as.numeric(as.character(mvm2)),
  ain     = as.numeric(as.character(ai)),
  mvm3    = factor(as.character(mvm3), levels = c("None", "Low", "High")),
  ai3     = factor(as.character(ai3),  levels = c("None", "Low", "High")),
  joint   = factor(case_when(mvm2n == 0 & ain == 0 ~ "Neither", mvm2n == 1 & ain == 0 ~ "MVM only",
                             mvm2n == 0 & ain == 1 ~ "AI only", TRUE ~ "Both MVM and AI"),
                   levels = c("Neither", "MVM only", "AI only", "Both MVM and AI")),
  boston  = as.integer(as.character(site) == "5")) %>%
  mutate(across(c(infant_sex), ~ factor(as.character(.x))))

# Gestational age rule (75), birthweight first set to missing under 300 g or over 6,000 g
clean_bw <- function(bw) ifelse(!is.na(bw) & (bw < 300 | bw > 6000), NA, bw)
ga_bad <- function(ga, bw, survived) {
  bw <- clean_bw(bw)
  !is.na(ga) & (ga > 44 |
                (ga < 20 & ((!is.na(bw) & bw >= 500) | survived)) |
                (ga >= 20 & ga <= 44 & !is.na(bw) & ((ga < 28 & bw > 2500) | (ga >= 37 & bw < 1000))))
}

# Stabilised IPCW (as 50 and 71): logistic denominator, intercept-only numerator
rw <- function(d, covs, outcome = "ih_obs", rows = rep(TRUE, nrow(d))) {
  dd <- d[rows, ]
  fd <- as.formula(paste(outcome, "~ mvm2 + ai +", paste(covs, collapse = " + ")))
  pd <- predict(glm(fd, data = dd, family = binomial(link = "logit"), na.action = na.exclude), newdata = dd, type = "response")
  pn <- predict(glm(as.formula(paste(outcome, "~ 1")), data = dd, family = binomial(link = "logit")), newdata = dd, type = "response")
  out <- rep(NA_real_, nrow(d)); out[rows] <- as.numeric(pn / pd); out
}

# Load a weighted long file (50) into lists of imputations: all 45,268 and examined 40,700
load_imp <- function(file) {
  w <- readRDS(file)
  raw <- read_sas(file.path(in_dir, "ncppbasa.sas7bdat"), col_select = c(MOMID, PREGID, CHILDID, C1092)) %>%
    mutate(C1092 = cn(C1092))
  all_imp <- w %>% filter(.imp > 0) %>% prep() %>%
    left_join(raw, by = c("MOMID", "PREGID", "CHILDID")) %>%
    mutate(foetal = as.integer(exclusion == 1 & C1092 %in% c(1, 2, 3, 11, 12)),
           ga_raw = as.numeric(gest_age),
           ga = ifelse(ga_bad(ga_raw, as.numeric(birthweight), exclusion == 0), NA, ga_raw),
           bw = clean_bw(as.numeric(birthweight))) %>%
    split(.$.imp)
  rm(w); invisible(gc())
  stopifnot(length(all_imp) == 50, all(sapply(all_imp, nrow) == 45268),
            sum(all_imp[[1]]$foetal) == 729)
  all_imp <- lapply(all_imp, function(d) { d$ipw9 <- rw(d, red9); d })
  ex <- lapply(all_imp, function(d) d %>% filter(!is.na(ih1), exclusion == 0) %>% arrange(MOMID))
  stopifnot(nrow(ex[[1]]) == 40700, sum(ex[[1]]$ih1) == 700, sum(ex[[1]]$ih2) == 930)
  list(all = all_imp, ex = ex)
}

# Fit in every imputation and pool with Rubin's rules (full covariance), with a cache
fit_pool_cached <- function(cache_env, key, rhs, wcol = NULL, outcome = "ih1", data, keep = "^joint") {
  if (!is.null(cache_env$fits[[key]])) return(cache_env$fits[[key]])
  cat("Fitting", key, "\n")
  f <- as.formula(paste(outcome, "~", rhs))
  one <- function(d) tryCatch({
    d$.w <- if (is.null(wcol)) rep(1, nrow(d)) else d[[wcol]]
    m <- geeglm(f, data = d, family = poisson(link = "log"), id = MOMID, corstr = "exchangeable", weights = .w)
    list(b = coef(m), V = vcov(m)) }, error = function(e) NULL)
  fits <- mclapply(data, one, mc.cores = n_cores)
  for (i in which(sapply(fits, is.null))) fits[[i]] <- one(data[[i]])
  fits <- Filter(Negate(is.null), fits)
  stopifnot(length(fits) == length(data))
  m <- length(fits)
  B <- do.call(rbind, lapply(fits, `[[`, "b"))
  terms <- grep(keep, colnames(B), value = TRUE)
  B <- B[, terms, drop = FALSE]
  W <- Reduce(`+`, lapply(fits, function(x) x$V[terms, terms, drop = FALSE])) / m
  res <- list(b = colMeans(B), V = W + (1 + 1/m) * cov(B), n_cases = sum(data[[1]][[outcome]]),
              n_obs = nrow(data[[1]]), n_imps = m)
  cache_env$fits[[key]] <- res
  if (!is.null(cache_env$file)) saveRDS(cache_env$fits, cache_env$file)
  res
}
new_cache <- function(file) { e <- new.env(); e$file <- file; e$fits <- if (file.exists(file)) readRDS(file) else list(); e }

lin <- function(fit, g) { e <- sum(g * fit$b); s <- sqrt(as.numeric(t(g) %*% fit$V %*% g))
  c(rr = exp(e), lci = exp(e - 1.96 * s), uci = exp(e + 1.96 * s)) }
term_rr <- function(fit, term) lin(fit, as.numeric(names(fit$b) == term))
contrast <- function(fit, plus, minus = NULL) { g <- setNames(rep(0, length(fit$b)), names(fit$b))
  g[plus] <- 1; if (!is.null(minus)) g[minus] <- -1; lin(fit, g) }
inter <- function(fit) {           # RERI and AP (additive scale), ratio of RRs (log scale), delta method
  r <- exp(fit$b[unname(jt)]); V <- fit$V[names(r), names(r)]
  dm <- function(est, g) { s <- sqrt(as.numeric(t(g) %*% V %*% g)); c(est, est - 1.96 * s, est + 1.96 * s) }
  reri <- r[[3]] - r[[1]] - r[[2]] + 1
  g <- c(-1, -1, 1); e <- sum(g * log(r)); s <- sqrt(as.numeric(t(g) %*% V %*% g))
  list(RERI = dm(reri, c(-r[[1]], -r[[2]], r[[3]])),
       AP = dm(reri / r[[3]], c(-r[[1]] / r[[3]], -r[[2]] / r[[3]], (r[[1]] + r[[2]] - 1) / r[[3]])),
       `Ratio of RRs` = c(exp(e), exp(e - 1.96 * s), exp(e + 1.96 * s)))
}
ev    <- function(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }
ev_ci <- function(l, u) ifelse(l <= 1 & u >= 1, 1, ifelse(l > 1, ev(l), ev(u)))
bound <- function(rr, ud = 1.64) rr * (ud - 1) / (ud - rr)
wsum  <- function(x) c(mean = mean(x), min = min(x), p1 = unname(quantile(x, .01)), p99 = unname(quantile(x, .99)), max = max(x))
