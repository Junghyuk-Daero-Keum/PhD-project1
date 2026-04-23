##%######################################################%##
#                                                          #
####     Calcutate extreme climate event non-tropic     ####
#                                                          #
##%######################################################%##

# This script extracts locations from non-tropical area in the dataset,
# and calculates extreme climate variables.
# For tropical area, see next script.

# Directories.
dataDir <- "0_data/"
inDir   <- "2_calculate_amax_amin/"
outDir  <- "3_calculate_extreme_climate_event_non-tropic/"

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


# Non-tropical subset (Latitude >= 23.5 or Latitude <= -23.5)
LPD_biotime_non <- LPD_biotime %>%
  filter(Latitude >= 23.5 | Latitude <= -23.5)

coords_non <- coords %>%
  filter(Coordinate %in% LPD_biotime_non$Coordinate)

cpc_data_non <- cpc_data %>%
  semi_join(coords_non %>% distinct(lat_idx, lon_idx),
            by = c("lat_idx", "lon_idx"))


# Get reference calendar.
# 365 calendar-day codes (MMDD integer), 
# using a non-leap year so Feb 29 is excluded by construction (cpc_data has Feb 29 removed already).
# Could be any non-leap year instead of 1994.
# 1994 is my birth year.
md_seq <- as.integer(format(seq(as.Date("1994-01-01"),
                                as.Date("1994-12-31"), by = "day"),
                            "%m%d"))
n_md <- length(md_seq)  

# For each calendar day (index 1..365), pre-compute the 15 md codes inside
# its centred 15-day window.
md_window <- lapply(seq_len(n_md), function(i) {
  md_seq[((i - 1 + (-7:7)) %% n_md) + 1L]
})

# Retain only runs of >= 3 consecutive days
flag_consec3 <- function(x) {
  x <- ifelse(is.na(x), FALSE, x)
  r <- rle(x)
  r$values <- r$values & (r$lengths >= 3)
  inverse.rle(r)
}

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
      tmax_hw_e = flag_consec3(tmax >= thr_tmax_hw),
      tmax_cs_e = flag_consec3(tmax <= thr_tmax_cs),
      tmin_hw_e = flag_consec3(tmin >= thr_tmin_hw),
      tmin_cs_e = flag_consec3(tmin <= thr_tmin_cs)
    ) %>%
    select(date, tmax_hw_e, tmax_cs_e, tmin_hw_e, tmin_cs_e)
}

cat(sprintf("Computing thresholds and events for %d grid cells...\n",
            n_distinct(paste(cpc_data_non$lat_idx, cpc_data_non$lon_idx))))
cpc_events <- cpc_data_non %>%
  group_by(lat_idx, lon_idx) %>%
  group_modify(~ compute_cell_events(.x)) %>%
  ungroup()


# Attach hemisphere (grid_lat) and assign calendar-year season label.
cpc_events <- cpc_events %>%
  left_join(coords_non %>% distinct(lat_idx, lon_idx, grid_lat),
            by = c("lat_idx", "lon_idx")) %>%
  mutate(
    mo = month(date),
    yr = year(date),
    season = case_when(
      grid_lat > 0 & mo %in% c(6, 7, 8)  ~ "S",
      grid_lat > 0 & mo %in% c(12, 1, 2) ~ "W",
      grid_lat < 0 & mo %in% c(12, 1, 2) ~ "S",
      grid_lat < 0 & mo %in% c(6, 7, 8)  ~ "W",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(season))


# One event day within (grid, year, season) => event occurred that season.
event_wide <- cpc_events %>%
  group_by(lat_idx, lon_idx, yr, season) %>%
  summarise(
    d_hw = any(tmax_hw_e),
    d_cs = any(tmax_cs_e),
    n_hw = any(tmin_hw_e),
    n_cs = any(tmin_cs_e),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from  = season,
    values_from = c(d_hw, d_cs, n_hw, n_cs),
    names_glue  = "{season}{.value}"
  )


# Attach to LPD_biotime_non and create the eight extreme climate variables.
to_yn <- function(x) if_else(x, "Y", "N")

LPD_biotime_non <- LPD_biotime_non %>%
  left_join(coords_non %>% select(Coordinate, lat_idx, lon_idx), by = "Coordinate") %>%
  mutate(event_year = Year - 1L) %>%
  left_join(event_wide, by = c("lat_idx", "lon_idx", "event_year" = "yr")) %>%
  mutate(
    SDHW = to_yn(Sd_hw),
    SDCS = to_yn(Sd_cs),
    SNHW = to_yn(Sn_hw),
    SNCS = to_yn(Sn_cs),
    WDHW = to_yn(Wd_hw),
    WDCS = to_yn(Wd_cs),
    WNHW = to_yn(Wn_hw),
    WNCS = to_yn(Wn_cs)
  ) %>%
  select(-lat_idx, -lon_idx, -event_year,
         -Sd_hw, -Sd_cs, -Sn_hw, -Sn_cs,
         -Wd_hw, -Wd_cs, -Wn_hw, -Wn_cs)

stopifnot(!anyNA(LPD_biotime_non[c("SDHW","SDCS","SNHW","SNCS",
                                    "WDHW","WDCS","WNHW","WNCS")]))


cat("\nEvent Y/N frequencies (non-tropical):\n")
for (v in c("SDHW","SDCS","WDHW","WDCS","SNHW","SNCS","WNHW","WNCS")) {
  cat(sprintf("  %s: ", v))
  print(table(LPD_biotime_non[[v]], useNA = "ifany"))
}

# Save prepared data & clean up.
saveRDS(object = LPD_biotime_non, file = paste0(outDir, "LPD_biotime_non.rds"))

t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
