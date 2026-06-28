##%######################################################%##
#                                                          #
####       Calculate extreme climate event tropic       ####
#                                                          #
##%######################################################%##

# This script extracts locations from tropical area in the dataset,
# and calculates extreme climate variables.

# Directories.
dataDir <- "0_data/"
inDir   <- "2_calculate_amax_amin/"
outDir  <- "4_calculate_extreme_climate_event_tropic/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(lubridate)

sessionInfo()


# Read required data.
LPD_biotime <- read_rds(paste0(inDir, "LPD_biotime.rds"))
coords      <- read_rds(paste0(inDir, "coords.rds"))
cpc_data    <- read_rds(paste0(inDir, "cpc_data.rds"))


# Tropical subset (-23.5 < Latitude < 23.5).
LPD_biotime_tropic <- LPD_biotime %>%
  filter(Latitude < 23.5 & Latitude > -23.5)

coords_tropic <- coords %>%
  filter(Coordinate %in% LPD_biotime_tropic$Coordinate)

cpc_data_tropic <- cpc_data %>%
  semi_join(coords_tropic %>% distinct(lat_idx, lon_idx),
            by = c("lat_idx", "lon_idx"))

# Get reference calendar.
# Transform date into MMDD code based on 365 day calendar (29 Feb data has been removed already).
# Use any non-leap year for backbone.
# 1994 is my birth year.
md_seq <- as.integer(format(seq(as.Date("1994-01-01"),
                                as.Date("1994-12-31"), by = "day"),
                            "%m%d"))
n_md <- length(md_seq)


# For each calendar day (index 1..365), create function to pre-compute the 15 md codes inside
# its centred 15-day window.
md_window <- lapply(seq_len(n_md), function(i) {
  md_seq[((i - 1 + (-7:7)) %% n_md) + 1L]
})

# Create function to retain only runs of >= 3 consecutive days of extreme event.
consec3 <- function(x) {
  x <- ifelse(is.na(x), FALSE, x)
  r <- rle(x)
  r$values <- r$values & (r$lengths >= 3)
  inverse.rle(r)
}

# Create function identifying extreme events.
compute_cell_events <- function(cell_df) {
  cell_df <- cell_df %>% mutate(md = month(date) * 100L + day(date))
  b <- cell_df %>% filter(year(date) >= 1980, year(date) <= 2000)

  thr_tmax_hw <- thr_tmax_cs <- numeric(n_md)
  thr_tmin_hw <- thr_tmin_cs <- numeric(n_md)

  for (i in seq_len(n_md)) {
    mask   <- b$md %in% md_window[[i]]
    q_tmax <- quantile(b$tmax[mask], c(0.1, 0.9), na.rm = TRUE)
    q_tmin <- quantile(b$tmin[mask], c(0.1, 0.9), na.rm = TRUE)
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

cpc_events <- cpc_data_tropic %>%
  group_by(lat_idx, lon_idx) %>%
  group_modify(~ compute_cell_events(.x)) %>%
  ungroup()

# One event day => event occurred that year (no season).
event_yr <- cpc_events %>%
  mutate(yr = year(date)) %>%
  group_by(lat_idx, lon_idx, yr) %>%
  summarise(
    d_hw = any(tmax_hw_e),
    d_cs = any(tmax_cs_e),
    n_hw = any(tmin_hw_e),
    n_cs = any(tmin_cs_e),
    .groups = "drop"
  )

# Attach to LPD_biotime_tropic and create the four extreme climate variables.
to_yn <- function(x) if_else(x, "Y", "N")

LPD_biotime_tropic <- LPD_biotime_tropic %>%
  left_join(coords_tropic %>% select(Coordinate, lat_idx, lon_idx), by = "Coordinate") %>%
  mutate(event_year = Year - 1L) %>%
  left_join(event_yr, by = c("lat_idx", "lon_idx", "event_year" = "yr")) %>%
  mutate(
    DHW = to_yn(d_hw),
    DCS = to_yn(d_cs),
    NHW = to_yn(n_hw),
    NCS = to_yn(n_cs)
  ) %>%
  select(-lat_idx, -lon_idx, -event_year,
         -d_hw, -d_cs, -n_hw, -n_cs)

stopifnot(!anyNA(LPD_biotime_tropic[c("DHW","DCS","NHW","NCS")]))


cat("\nEvent Y/N frequencies (tropical):\n")
for (v in c("DHW","DCS","NHW","NCS")) {
  cat(sprintf("  %s: ", v))
  print(table(LPD_biotime_tropic[[v]], useNA = "ifany"))
}

# Save prepared data & clean up.
saveRDS(object = LPD_biotime_tropic, file = paste0(outDir, "LPD_biotime_tropic.rds"))

t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
