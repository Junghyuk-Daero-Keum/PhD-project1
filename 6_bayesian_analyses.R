##%######################################################%##
#                                                          #
####                 Bayesian analyses                  ####
#                                                          #
##%######################################################%##

# This script runs main bayesian analyses.


# Directories.
inDir   <- "5_extract_species_diel_pattern/"
outDir  <- "6_bayesian_analyses/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(brms)
library(nlme)
library(car)

sessionInfo()


# Read required data.
LPD_biotime_non    <- read_rds(paste0(inDir, "LPD_biotime_non.rds"))
LPD_biotime_tropic <- read_rds(paste0(inDir, "LPD_biotime_tropic.rds"))


# Subset by diel pattern.
LPD_biotime_non_D    <- LPD_biotime_non    %>% filter(Activity_time == "Diurnal")
LPD_biotime_non_N    <- LPD_biotime_non    %>% filter(Activity_time == "Nocturnal")
LPD_biotime_tropic_D <- LPD_biotime_tropic %>% filter(Activity_time == "Diurnal")
LPD_biotime_tropic_N <- LPD_biotime_tropic %>% filter(Activity_time == "Nocturnal")


# Model formulas.
formula_non <- Lambda ~ `ΔAmax` + `ΔAmin` +
  SDHW + SDCS + WDHW + WDCS + SNHW + SNCS + WNHW + WNCS +
  (1 | Binomial) + (1 | Coordinate) + (1 | Time_series_id)

formula_tropic <- Lambda ~ `ΔAmax` + `ΔAmin` +
  DHW + DCS + NHW + NCS +
  (1 | Binomial) + (1 | Coordinate) + (1 | Time_series_id)


# Fit Bayesian hierarchical models.
# brms defaults: 4 chains, 2000 iterations (1000 warmup + 1000 sampling).
n_cores <- parallel::detectCores()

fit_non      <- brm(formula_non,    data = LPD_biotime_non,      cores = n_cores, seed = 1)
fit_non_D    <- brm(formula_non,    data = LPD_biotime_non_D,    cores = n_cores, seed = 1)
fit_non_N    <- brm(formula_non,    data = LPD_biotime_non_N,    cores = n_cores, seed = 1)

fit_tropic   <- brm(formula_tropic, data = LPD_biotime_tropic,   cores = n_cores, seed = 1)
fit_tropic_D <- brm(formula_tropic, data = LPD_biotime_tropic_D, cores = n_cores, seed = 1)
fit_tropic_N <- brm(formula_tropic, data = LPD_biotime_tropic_N, cores = n_cores, seed = 1)


# Print brms summaries.
cat("\n=== brms: non-tropic (all)       ===\n"); print(summary(fit_non))
cat("\n=== brms: non-tropic (Diurnal)   ===\n"); print(summary(fit_non_D))
cat("\n=== brms: non-tropic (Nocturnal) ===\n"); print(summary(fit_non_N))
cat("\n=== brms: tropic     (all)       ===\n"); print(summary(fit_tropic))
cat("\n=== brms: tropic     (Diurnal)   ===\n"); print(summary(fit_tropic_D))
cat("\n=== brms: tropic     (Nocturnal) ===\n"); print(summary(fit_tropic_N))


# Population size change (%) per one-SD increase in ΔAmax, using each subset's own SD.
amax_pct <- function(fit, data, label) {
  b <- fixef(fit)["ΔAmax", c("Estimate", "Q2.5", "Q97.5")]
  s <- sd(data$`ΔAmax`)
  tibble(Subset   = label,
         SD_ΔAmax = s,
         Estimate = (10^(b[1] * s) - 1) * 100,
         Q2.5     = (10^(b[2] * s) - 1) * 100,
         Q97.5    = (10^(b[3] * s) - 1) * 100)
}

cat("\n=== Population size change (%) per one-SD increase in ΔAmax ===\n")
print(bind_rows(
  amax_pct(fit_non,   LPD_biotime_non,   "non-tropic (all)"),
  amax_pct(fit_non_D, LPD_biotime_non_D, "non-tropic (Diurnal)")
))


# VIF check via frequentist lme counterparts.
# Same fixed-effect structure as the brms models; vif() flags collinear predictors.
fixed_non <- Lambda ~ `ΔAmax` + `ΔAmin` +
  SDHW + SDCS + WDHW + WDCS + SNHW + SNCS + WNHW + WNCS

fixed_tropic <- Lambda ~ `ΔAmax` + `ΔAmin` + DHW + DCS + NHW + NCS

rand <- list(~1 | Binomial, ~1 | Coordinate, ~1 | Time_series_id)

lme_non      <- lme(fixed_non,    random = rand, data = LPD_biotime_non)
lme_non_D    <- lme(fixed_non,    random = rand, data = LPD_biotime_non_D)
lme_non_N    <- lme(fixed_non,    random = rand, data = LPD_biotime_non_N)

lme_tropic   <- lme(fixed_tropic, random = rand, data = LPD_biotime_tropic)
lme_tropic_D <- lme(fixed_tropic, random = rand, data = LPD_biotime_tropic_D)
lme_tropic_N <- lme(fixed_tropic, random = rand, data = LPD_biotime_tropic_N)

# Print lme summaries and VIFs.
print_lme <- function(label, m) {
  cat(sprintf("\n=== lme: %s ===\n", label))
  print(summary(m))
  cat("VIF:\n"); print(vif(m))
  }
print_lme("non-tropic (all)",       lme_non)
print_lme("non-tropic (Diurnal)",   lme_non_D)
print_lme("non-tropic (Nocturnal)", lme_non_N)
print_lme("tropic     (all)",       lme_tropic)
print_lme("tropic     (Diurnal)",   lme_tropic_D)
print_lme("tropic     (Nocturnal)", lme_tropic_N)


# Save prepared data & clean up.
saveRDS(fit_non,      file = paste0(outDir, "fit_non.rds"))
saveRDS(fit_non_D,    file = paste0(outDir, "fit_non_D.rds"))
saveRDS(fit_non_N,    file = paste0(outDir, "fit_non_N.rds"))
saveRDS(fit_tropic,   file = paste0(outDir, "fit_tropic.rds"))
saveRDS(fit_tropic_D, file = paste0(outDir, "fit_tropic_D.rds"))
saveRDS(fit_tropic_N, file = paste0(outDir, "fit_tropic_N.rds"))


t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
