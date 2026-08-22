##%######################################################%##
#                                                          #
####                   8515 results                     ####
#                                                          #
##%######################################################%##

# This script produces the forest plot, PPC figure, and MCMC diagnostics table
# for the bayesian analyses using 85th and 15th percentile threshold for extreme climate variables.

# Directories.
dataDir <- "0_data/"
inDir   <- "2_calculate_amax_amin/"
outDir  <- "16_8515_results/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(brms)
library(patchwork)
library(lubridate)

sessionInfo()

# Read required data.
LPD_biotime <- read_rds(paste0(inDir, "LPD_biotime.rds"))
coords      <- read_rds(paste0(inDir, "coords.rds"))
cpc_data    <- read_rds(paste0(inDir, "cpc_data.rds"))

# Reference calendar.
md_seq    <- as.integer(format(seq(as.Date("1994-01-01"), as.Date("1994-12-31"), by = "day"), "%m%d"))
n_md      <- length(md_seq)
md_window <- lapply(seq_len(n_md), function(i) {
  md_seq[((i - 1 + (-7:7)) %% n_md) + 1L]
})

consec3 <- function(x) {
  x <- ifelse(is.na(x), FALSE, x)
  r <- rle(x); r$values <- r$values & (r$lengths >= 3); inverse.rle(r)
}

# Compute events with 85th/15th percentile threshold.
compute_cell_events <- function(cell_df) {
  cell_df <- cell_df %>% mutate(md = month(date) * 100L + day(date))
  b <- cell_df %>% filter(year(date) >= 1980, year(date) <= 2000)

  thr_tmax_hw <- thr_tmax_cs <- numeric(n_md)
  thr_tmin_hw <- thr_tmin_cs <- numeric(n_md)

  for (i in seq_len(n_md)) {
    mask   <- b$md %in% md_window[[i]]
    q_tmax <- quantile(b$tmax[mask], c(0.15, 0.85), na.rm = TRUE)
    q_tmin <- quantile(b$tmin[mask], c(0.15, 0.85), na.rm = TRUE)
    thr_tmax_cs[i] <- q_tmax[[1]]; thr_tmax_hw[i] <- q_tmax[[2]]
    thr_tmin_cs[i] <- q_tmin[[1]]; thr_tmin_hw[i] <- q_tmin[[2]]
  }

  thr <- tibble(md = md_seq,
                thr_tmax_hw = thr_tmax_hw, thr_tmax_cs = thr_tmax_cs,
                thr_tmin_hw = thr_tmin_hw, thr_tmin_cs = thr_tmin_cs)

  cell_df %>%
    arrange(date) %>%
    left_join(thr, by = "md") %>%
    mutate(
      tmax_hw_e = consec3(tmax >= thr_tmax_hw),
      tmax_cs_e = consec3(tmax <= thr_tmax_cs),
      tmin_hw_e = consec3(tmin >= thr_tmin_hw),
      tmin_cs_e = consec3(tmin <= thr_tmin_cs)
    ) %>%
    select(date, tmax_hw_e, tmax_cs_e, tmin_hw_e, tmin_cs_e)
}

cat(sprintf("Computing 85/15 thresholds for %d grid cells...\n",
            n_distinct(paste(cpc_data$lat_idx, cpc_data$lon_idx))))
cpc_events <- cpc_data %>%
  group_by(lat_idx, lon_idx) %>%
  group_modify(~ compute_cell_events(.x)) %>%
  ungroup()

# Non-tropic: seasonal event attachment.
to_yn <- function(x) if_else(x, "Y", "N")

LPD_biotime_non <- LPD_biotime %>% filter(Latitude >= 23.5 | Latitude <= -23.5)
coords_non      <- coords %>% filter(Coordinate %in% LPD_biotime_non$Coordinate)

event_wide_non <- cpc_events %>%
  semi_join(coords_non %>% distinct(lat_idx, lon_idx), by = c("lat_idx", "lon_idx")) %>%
  left_join(coords_non %>% distinct(lat_idx, lon_idx, grid_lat), by = c("lat_idx", "lon_idx")) %>%
  mutate(mo = month(date), yr = year(date),
         season = case_when(
           grid_lat > 0 & mo %in% c(6, 7, 8)  ~ "S",
           grid_lat > 0 & mo %in% c(12, 1, 2) ~ "W",
           grid_lat < 0 & mo %in% c(12, 1, 2) ~ "S",
           grid_lat < 0 & mo %in% c(6, 7, 8)  ~ "W",
           TRUE ~ NA_character_)) %>%
  filter(!is.na(season)) %>%
  group_by(lat_idx, lon_idx, yr, season) %>%
  summarise(d_hw = any(tmax_hw_e), d_cs = any(tmax_cs_e),
            n_hw = any(tmin_hw_e), n_cs = any(tmin_cs_e), .groups = "drop") %>%
  pivot_wider(names_from = season, values_from = c(d_hw, d_cs, n_hw, n_cs),
              names_glue = "{season}{.value}")

LPD_biotime_non <- LPD_biotime_non %>%
  left_join(coords_non %>% select(Coordinate, lat_idx, lon_idx), by = "Coordinate") %>%
  mutate(event_year = Year - 1L) %>%
  left_join(event_wide_non, by = c("lat_idx", "lon_idx", "event_year" = "yr")) %>%
  mutate(
    SDHW = to_yn(Sd_hw), SDCS = to_yn(Sd_cs),
    SNHW = to_yn(Sn_hw), SNCS = to_yn(Sn_cs),
    WDHW = to_yn(Wd_hw), WDCS = to_yn(Wd_cs),
    WNHW = to_yn(Wn_hw), WNCS = to_yn(Wn_cs)
  ) %>%
  select(-lat_idx, -lon_idx, -event_year,
         -Sd_hw, -Sd_cs, -Sn_hw, -Sn_cs,
         -Wd_hw, -Wd_cs, -Wn_hw, -Wn_cs)

stopifnot(!anyNA(LPD_biotime_non[c("SDHW","SDCS","SNHW","SNCS","WDHW","WDCS","WNHW","WNCS")]))

# Tropic: annual event attachment.
LPD_biotime_tropic <- LPD_biotime %>% filter(Latitude < 23.5 & Latitude > -23.5)
coords_tropic      <- coords %>% filter(Coordinate %in% LPD_biotime_tropic$Coordinate)

event_yr_tropic <- cpc_events %>%
  semi_join(coords_tropic %>% distinct(lat_idx, lon_idx), by = c("lat_idx", "lon_idx")) %>%
  mutate(yr = year(date)) %>%
  group_by(lat_idx, lon_idx, yr) %>%
  summarise(d_hw = any(tmax_hw_e), d_cs = any(tmax_cs_e),
            n_hw = any(tmin_hw_e), n_cs = any(tmin_cs_e), .groups = "drop")

LPD_biotime_tropic <- LPD_biotime_tropic %>%
  left_join(coords_tropic %>% select(Coordinate, lat_idx, lon_idx), by = "Coordinate") %>%
  mutate(event_year = Year - 1L) %>%
  left_join(event_yr_tropic, by = c("lat_idx", "lon_idx", "event_year" = "yr")) %>%
  mutate(DHW = to_yn(d_hw), DCS = to_yn(d_cs),
         NHW = to_yn(n_hw), NCS = to_yn(n_cs)) %>%
  select(-lat_idx, -lon_idx, -event_year, -d_hw, -d_cs, -n_hw, -n_cs)

stopifnot(!anyNA(LPD_biotime_tropic[c("DHW","DCS","NHW","NCS")]))

# Diel pattern.
squambase <- read.csv(paste0(dataDir, "Supplementary_Table_S1_-_squamBase1.csv"))
repttrait <- read.csv(paste0(dataDir, "ReptTraits dataset v1-2.csv"), fileEncoding = "latin1")

sb <- squambase %>%
  select(Binomial = Species.name..Binomial., Activity_time = Activity.time) %>%
  filter(Activity_time %in% c("Diurnal", "Nocturnal")) %>%
  distinct(Binomial, .keep_all = TRUE)

rt <- repttrait %>%
  select(Binomial = Species, Activity_time = Active.time) %>%
  filter(Activity_time %in% c("Diurnal", "Nocturnal")) %>%
  distinct(Binomial, .keep_all = TRUE)

diel_lookup <- full_join(sb, rt, by = "Binomial", suffix = c("_sb", "_rt")) %>%
  mutate(Activity_time = coalesce(Activity_time_sb, Activity_time_rt)) %>%
  select(Binomial, Activity_time)

LPD_biotime_non    <- LPD_biotime_non    %>% left_join(diel_lookup, by = c("rdb_binomial" = "Binomial"))
LPD_biotime_tropic <- LPD_biotime_tropic %>% left_join(diel_lookup, by = c("rdb_binomial" = "Binomial"))

LPD_biotime_non    <- LPD_biotime_non    %>% filter(Lambda != 0)
LPD_biotime_tropic <- LPD_biotime_tropic %>% filter(Lambda != 0)


# Save prepared data & clean up.
saveRDS(object = LPD_biotime_non,    file = paste0(outDir, "LPD_biotime_non_8515.rds"))
saveRDS(object = LPD_biotime_tropic, file = paste0(outDir, "LPD_biotime_tropic_8515.rds"))

t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
