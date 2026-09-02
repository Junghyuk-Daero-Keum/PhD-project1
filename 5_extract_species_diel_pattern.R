##%######################################################%##
#                                                          #
####           Extract species diel pattern             ####
#                                                          #
##%######################################################%##

# This script extracts diel pattern for each species.

# Directories.
dataDir       <- "0_data/"
inDir_non     <- "3_calculate_extreme_climate_event_non-tropic/"
inDir_tropic  <- "4_calculate_extreme_climate_event_tropic/"
outDir        <- "5_extract_species_diel_pattern/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)

sessionInfo()


# Read required data.
LPD_biotime_non    <- read_rds(paste0(inDir_non,    "LPD_biotime_non.rds"))
LPD_biotime_tropic <- read_rds(paste0(inDir_tropic, "LPD_biotime_tropic.rds"))

squambase <- read.csv(paste0(dataDir, "Supplementary_Table_S1_-_squamBase1.csv"))
# ReptTraits header contains non-ASCII (e.g., "degrees C"), so use latin1.
repttrait <- read.csv(paste0(dataDir, "ReptTraits dataset v1-2.csv"),
                      fileEncoding = "latin1")


# Build a diel-pattern lookup table. Take from Squambase first, if no value, from Repttrait.
sb <- squambase %>%
  select(Binomial = Species.name..Binomial., Activity_time = Activity.time) %>%
  filter(Activity_time %in% c("Diurnal", "Nocturnal")) %>%
  distinct(Binomial, .keep_all = TRUE)

rt <- repttrait %>%
  select(Binomial = Species, Activity_time = Active.time) %>%
  filter(Activity_time %in% c("Diurnal", "Nocturnal")) %>%
  distinct(Binomial, .keep_all = TRUE)

diel_lookup <- full_join(sb, rt, by = "Binomial",
                         suffix = c("_sb", "_rt")) %>%
  mutate(Activity_time = coalesce(Activity_time_sb, Activity_time_rt)) %>%
  select(Binomial, Activity_time)

# Attach diel pattern to each LPD_biotime subset.
LPD_biotime_non    <- LPD_biotime_non    %>% left_join(diel_lookup, by = c("rdb_binomial" = "Binomial"))
LPD_biotime_tropic <- LPD_biotime_tropic %>% left_join(diel_lookup, by = c("rdb_binomial" = "Binomial"))


# Report diel-pattern coverage.
cat("\nNon-tropical Activity_time:\n")
print(table(LPD_biotime_non$Activity_time, useNA = "ifany"))

cat("\nTropical Activity_time:\n")
print(table(LPD_biotime_tropic$Activity_time, useNA = "ifany"))

# Check coverage summary across both subsets.
summary_tbl <- bind_rows(
  "Non-tropical" = LPD_biotime_non    %>% count(Activity_time),
  "Tropical"     = LPD_biotime_tropic %>% count(Activity_time),
  .id = "Region"
) %>%
  mutate(Activity_time = replace_na(Activity_time, "NA")) %>%
  pivot_wider(names_from = Activity_time, values_from = n, values_fill = 0) %>%
  mutate(Coverage = sprintf("%.1f%%",
                            (Diurnal + Nocturnal) /
                              (Diurnal + Nocturnal + `NA`) * 100)) %>%
  select(Region, Diurnal, Nocturnal, `NA`, Coverage)

cat("\nDiel-pattern coverage summary:\n")
print(summary_tbl)

# Event Y/N frequency table by region and diel subset.
non_vars    <- c("SDHW", "SDCS", "WDHW", "WDCS", "SNHW", "SNCS", "WNHW", "WNCS")
tropic_vars <- c("DHW", "DCS", "NHW", "NCS")

count_events <- function(df, vars, region, subset) {
  bind_rows(lapply(vars, function(v) {
    tbl <- table(df[[v]])
    tibble(Region  = region,
           Subset  = subset,
           Variable = v,
           N       = as.integer(tbl["N"]),
           Y       = as.integer(tbl["Y"]))
  }))
}

event_freq_tbl <- bind_rows(
  count_events(LPD_biotime_non,                                         non_vars,    "Non-tropic", "All"),
  count_events(LPD_biotime_non %>% filter(Activity_time == "Diurnal"),  non_vars,    "Non-tropic", "Diurnal"),
  count_events(LPD_biotime_non %>% filter(Activity_time == "Nocturnal"),non_vars,    "Non-tropic", "Nocturnal"),
  count_events(LPD_biotime_tropic,                                       tropic_vars, "Tropic",     "All"),
  count_events(LPD_biotime_tropic %>% filter(Activity_time == "Diurnal"),  tropic_vars, "Tropic",  "Diurnal"),
  count_events(LPD_biotime_tropic %>% filter(Activity_time == "Nocturnal"),tropic_vars, "Tropic",  "Nocturnal")
)

write_csv(event_freq_tbl, paste0(outDir, "event_frequency.csv"))

cat("\nEvent Y/N frequency by region and diel subset:\n")
print(event_freq_tbl, n = Inf)

# Save current LPD_biotime datasets for supplementary analyses.
# Then remove lambda = 0 rows.
saveRDS(LPD_biotime_non,    file = paste0(outDir, "LPD_biotime_non_0.rds"))
saveRDS(LPD_biotime_tropic, file = paste0(outDir, "LPD_biotime_tropic_0.rds"))

LPD_biotime_non    <- LPD_biotime_non    %>% filter(Lambda != 0)
LPD_biotime_tropic <- LPD_biotime_tropic %>% filter(Lambda != 0)

# Number of lambda estimates per population (time series).
bind_rows(LPD_biotime_non, LPD_biotime_tropic) %>%
  count(Time_series_id) %>%
  summarise(Mean = mean(n), Min = min(n), Max = max(n)) %>%
  print()


# Save prepared data & clean up.
write_csv(LPD_biotime_non,    paste0(outDir, "LPD_biotime_non.csv"))
write_csv(LPD_biotime_tropic, paste0(outDir, "LPD_biotime_tropic.csv"))

saveRDS(LPD_biotime_non,    file = paste0(outDir, "LPD_biotime_non.rds"))
saveRDS(LPD_biotime_tropic, file = paste0(outDir, "LPD_biotime_tropic.rds"))

t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
