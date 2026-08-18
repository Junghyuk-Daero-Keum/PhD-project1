##%######################################################%##
#                                                          #
####               Mean model comparison                ####
#                                                          #
##%######################################################%##

# This script compares the explanatory power between mean-temp only models and full models.


# Directories.
dataDir          <- "0_data/"
inDir_LPD_biotime<- "5_extract_species_diel_pattern/"
inDir_amean      <- "2_calculate_amax_amin/"
inDir_bayesian   <- "6_bayesian_analyses/"
outDir           <- "8_mean_model_comparison/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(brms)

sessionInfo()

# Read required data.
LPD_biotime_non    <- read_rds(paste0(inDir_LPD_biotime, "LPD_biotime_non.rds"))
LPD_biotime_tropic <- read_rds(paste0(inDir_LPD_biotime, "LPD_biotime_tropic.rds"))

# Calculate ΔAmean (same pipeline as ΔAmax/ΔAmin in script 2 but on daily mean temp.).
coords   <- read_rds(paste0(inDir_amean, "coords.rds"))
cpc_data <- read_rds(paste0(inDir_amean, "cpc_data.rds"))

# Mean temp. is calculated as mean of max and min temp.
cpc_data <- cpc_data %>% mutate(tmean = (tmax + tmin) / 2)

annual_means_tmean <- cpc_data %>%
  mutate(year = lubridate::year(date)) %>%
  group_by(lat_idx, lon_idx, year) %>%
  summarise(mean_tmean = mean(tmean, na.rm = TRUE), .groups = "drop")

# Monthly-SD baseline for tmean (252 monthly means over 1980-2000).
baseline_tmean <- cpc_data %>%
  filter(lubridate::year(date) >= 1980, lubridate::year(date) <= 2000) %>%
  mutate(year  = lubridate::year(date),
         month = lubridate::month(date)) %>%
  group_by(lat_idx, lon_idx, year, month) %>%
  summarise(monthly_tmean = mean(tmean, na.rm = TRUE), .groups = "drop") %>%
  group_by(lat_idx, lon_idx) %>%
  summarise(baseline_sd_tmean = sd(monthly_tmean),
            n_months          = n(),
            .groups = "drop")

cat(sprintf("\nMonthly-SD tmean baseline: %d cells, n_months range [%d, %d] (expected 252)\n",
            nrow(baseline_tmean),
            min(baseline_tmean$n_months), max(baseline_tmean$n_months)))

# Function to calculate ΔAmean.
attach_Amean <- function(df) {
  df %>%
    left_join(coords %>% select(Coordinate, lat_idx, lon_idx), by = "Coordinate") %>%
    left_join(annual_means_tmean, by = c("lat_idx", "lon_idx", "Year" = "year")) %>%
    rename(mean_tmean_now = mean_tmean) %>%
    mutate(year_minus4 = Year - 4L) %>%
    left_join(annual_means_tmean, by = c("lat_idx", "lon_idx", "year_minus4" = "year")) %>%
    rename(mean_tmean_prev = mean_tmean) %>%
    left_join(baseline_tmean %>% select(lat_idx, lon_idx, baseline_sd_tmean),
              by = c("lat_idx", "lon_idx")) %>%
    mutate(ΔAmean = (mean_tmean_now - mean_tmean_prev) / baseline_sd_tmean / 4) %>%
    select(-mean_tmean_now, -mean_tmean_prev, -baseline_sd_tmean,
           -year_minus4, -lat_idx, -lon_idx)
}

LPD_biotime_non    <- attach_Amean(LPD_biotime_non)
LPD_biotime_tropic <- attach_Amean(LPD_biotime_tropic)

stopifnot(!anyNA(LPD_biotime_non$ΔAmean),
          !anyNA(LPD_biotime_tropic$ΔAmean))

rm(cpc_data, annual_means_tmean, baseline_tmean)

# Subset by diel pattern.
LPD_biotime_non_D    <- LPD_biotime_non    %>% filter(Activity_time == "Diurnal")
LPD_biotime_non_N    <- LPD_biotime_non    %>% filter(Activity_time == "Nocturnal")
LPD_biotime_tropic_D <- LPD_biotime_tropic %>% filter(Activity_time == "Diurnal")
LPD_biotime_tropic_N <- LPD_biotime_tropic %>% filter(Activity_time == "Nocturnal")

# Fit Model A: Lambda ~ ΔAmean + random effects. Random-effect structure matches Model B.
formula_mean <- Lambda ~ `ΔAmean` +
  (1 | Binomial) + (1 | Coordinate) + (1 | Time_series_id)

n_cores <- parallel::detectCores()

fitA_non      <- brm(formula_mean, data = LPD_biotime_non,      cores = n_cores, seed = 1)
fitA_non_D    <- brm(formula_mean, data = LPD_biotime_non_D,    cores = n_cores, seed = 1)
fitA_non_N    <- brm(formula_mean, data = LPD_biotime_non_N,    cores = n_cores, seed = 1)
fitA_tropic   <- brm(formula_mean, data = LPD_biotime_tropic,   cores = n_cores, seed = 1)
fitA_tropic_D <- brm(formula_mean, data = LPD_biotime_tropic_D, cores = n_cores, seed = 1)
fitA_tropic_N <- brm(formula_mean, data = LPD_biotime_tropic_N, cores = n_cores, seed = 1)


cat("\n=== Model A: non-tropic (all)       ===\n"); print(summary(fitA_non))
cat("\n=== Model A: non-tropic (Diurnal)   ===\n"); print(summary(fitA_non_D))
cat("\n=== Model A: non-tropic (Nocturnal) ===\n"); print(summary(fitA_non_N))
cat("\n=== Model A: tropic     (all)       ===\n"); print(summary(fitA_tropic))
cat("\n=== Model A: tropic     (Diurnal)   ===\n"); print(summary(fitA_tropic_D))
cat("\n=== Model A: tropic     (Nocturnal) ===\n"); print(summary(fitA_tropic_N))

# Load Model B (original full model) fits from script 6 output.
fitB_non      <- read_rds(paste0(inDir_bayesian, "fit_non.rds"))
fitB_non_D    <- read_rds(paste0(inDir_bayesian, "fit_non_D.rds"))
fitB_non_N    <- read_rds(paste0(inDir_bayesian, "fit_non_N.rds"))
fitB_tropic   <- read_rds(paste0(inDir_bayesian, "fit_tropic.rds"))
fitB_tropic_D <- read_rds(paste0(inDir_bayesian, "fit_tropic_D.rds"))
fitB_tropic_N <- read_rds(paste0(inDir_bayesian, "fit_tropic_N.rds"))

# Sanity check: loo_compare requires identical observation sets.
check_nobs <- function(label, fA, fB) {
  cat(sprintf("  %s: Model A nobs = %d, Model B nobs = %d\n",
              label, nobs(fA), nobs(fB)))
  stopifnot(nobs(fA) == nobs(fB))
}
cat("\n=== Observation count check ===\n")
check_nobs("non-tropic (all)",       fitA_non,      fitB_non)
check_nobs("non-tropic (Diurnal)",   fitA_non_D,    fitB_non_D)
check_nobs("non-tropic (Nocturnal)", fitA_non_N,    fitB_non_N)
check_nobs("tropic (all)",           fitA_tropic,   fitB_tropic)
check_nobs("tropic (Diurnal)",       fitA_tropic_D, fitB_tropic_D)
check_nobs("tropic (Nocturnal)",     fitA_tropic_N, fitB_tropic_N)

# Attach LOO criterion to every fit (enables loo_R2 and loo_compare).
# reloo = TRUE: if any observation has Pareto k > 0.7, refit leaving that obs out
# to get an exact LOO contribution. No-op when all k are fine.
reloo_args <- list(cores = n_cores)

fitA_non      <- add_criterion(fitA_non,      "loo", reloo = TRUE, reloo_args = reloo_args)
fitA_non_D    <- add_criterion(fitA_non_D,    "loo", reloo = TRUE, reloo_args = reloo_args)
fitA_non_N    <- add_criterion(fitA_non_N,    "loo", reloo = TRUE, reloo_args = reloo_args)
fitA_tropic   <- add_criterion(fitA_tropic,   "loo", reloo = TRUE, reloo_args = reloo_args)
fitA_tropic_D <- add_criterion(fitA_tropic_D, "loo", reloo = TRUE, reloo_args = reloo_args)
fitA_tropic_N <- add_criterion(fitA_tropic_N, "loo", reloo = TRUE, reloo_args = reloo_args)

fitB_non      <- add_criterion(fitB_non,      "loo", reloo = TRUE, reloo_args = reloo_args)
fitB_non_D    <- add_criterion(fitB_non_D,    "loo", reloo = TRUE, reloo_args = reloo_args)
fitB_non_N    <- add_criterion(fitB_non_N,    "loo", reloo = TRUE, reloo_args = reloo_args)
fitB_tropic   <- add_criterion(fitB_tropic,   "loo", reloo = TRUE, reloo_args = reloo_args)
fitB_tropic_D <- add_criterion(fitB_tropic_D, "loo", reloo = TRUE, reloo_args = reloo_args)
fitB_tropic_N <- add_criterion(fitB_tropic_N, "loo", reloo = TRUE, reloo_args = reloo_args)

# Pairwise comparison: bayes_R2 (in-sample), loo_R2 (out-of-sample), loo_compare (ΔELPD).
fmt_r2 <- function(x) sprintf("%.4f [%.4f, %.4f]",
                              x[1, "Estimate"], x[1, "Q2.5"], x[1, "Q97.5"])

compare_pair <- function(label, fA, fB) {
  cat(sprintf("\n========== %s ==========\n", label))

  bA      <- bayes_R2(fA);               bB      <- bayes_R2(fB)
  bA_marg <- bayes_R2(fA, re_formula = NA); bB_marg <- bayes_R2(fB, re_formula = NA)

  cat("\n-- Bayesian R^2 conditional (in-sample, mean [95% CI]) --\n")
  cat(sprintf("  Model A (ΔAmean only): %s\n", fmt_r2(bA)))
  cat(sprintf("  Model B (full)      : %s\n", fmt_r2(bB)))

  cat("\n-- Bayesian R^2 marginal (fixed effects only, mean [95% CI]) --\n")
  cat(sprintf("  Model A (ΔAmean only): %s\n", fmt_r2(bA_marg)))
  cat(sprintf("  Model B (full)      : %s\n", fmt_r2(bB_marg)))

  cat("\n-- loo_compare (best listed first; elpd_diff relative to best) --\n")
  cmp <- loo_compare(fA, fB)
  print(cmp)

  tibble(
    subset               = label,
    bayes_R2_A_mean      = bA[1, "Estimate"],      bayes_R2_A_low      = bA[1, "Q2.5"],      bayes_R2_A_high      = bA[1, "Q97.5"],
    bayes_R2_B_mean      = bB[1, "Estimate"],      bayes_R2_B_low      = bB[1, "Q2.5"],       bayes_R2_B_high      = bB[1, "Q97.5"],
    bayes_R2_marg_A_mean = bA_marg[1, "Estimate"], bayes_R2_marg_A_low = bA_marg[1, "Q2.5"], bayes_R2_marg_A_high = bA_marg[1, "Q97.5"],
    bayes_R2_marg_B_mean = bB_marg[1, "Estimate"], bayes_R2_marg_B_low = bB_marg[1, "Q2.5"], bayes_R2_marg_B_high = bB_marg[1, "Q97.5"],
    best_model           = rownames(cmp)[1],
    elpd_diff            = cmp[2, "elpd_diff"],
    se_diff              = cmp[2, "se_diff"]
  )
}

summary_tbl <- bind_rows(
  compare_pair("non-tropic (all)",       fitA_non,      fitB_non),
  compare_pair("non-tropic (Diurnal)",   fitA_non_D,    fitB_non_D),
  compare_pair("non-tropic (Nocturnal)", fitA_non_N,    fitB_non_N),
  compare_pair("tropic (all)",           fitA_tropic,   fitB_tropic),
  compare_pair("tropic (Diurnal)",       fitA_tropic_D, fitB_tropic_D),
  compare_pair("tropic (Nocturnal)",     fitA_tropic_N, fitB_tropic_N)
)

cat("\n\n=== Summary table ===\n")
print(summary_tbl, width = Inf)

# Save Model A fits (with loo attached) and summary table.
saveRDS(fitA_non,      file = paste0(outDir, "fitA_non.rds"))
saveRDS(fitA_non_D,    file = paste0(outDir, "fitA_non_D.rds"))
saveRDS(fitA_non_N,    file = paste0(outDir, "fitA_non_N.rds"))
saveRDS(fitA_tropic,   file = paste0(outDir, "fitA_tropic.rds"))
saveRDS(fitA_tropic_D, file = paste0(outDir, "fitA_tropic_D.rds"))
saveRDS(fitA_tropic_N, file = paste0(outDir, "fitA_tropic_N.rds"))

write_csv(summary_tbl, paste0(outDir, "model_comparison_summary.csv"))
saveRDS(summary_tbl,   paste0(outDir, "model_comparison_summary.rds"))


# Clean up.
t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
