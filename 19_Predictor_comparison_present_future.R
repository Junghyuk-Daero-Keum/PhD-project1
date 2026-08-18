##%######################################################%##
#                                                          #
####       Predictor comparison: present vs future      ####
#                                                          #
##%######################################################%##

# This script compute and compare present-day and future predictor values (extreme event rates, ΔAmax, ΔAmin)
# to identify mechanisms driving projected future population change.


# Directories.
dataDir      <- "0_data/"
inDir_loc    <- "5_extract_species_diel_pattern/"
inDir_cpc    <- "2_calculate_amax_amin/"
inDir_future <- "10_future_map/"
outDir       <- "19_Predictor_comparison_present_future/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(ncdf4)
library(lubridate)

sessionInfo()

# Read required data.
LPD_non    <- read_rds(paste0(inDir_loc, "LPD_biotime_non.rds"))
LPD_tropic <- read_rds(paste0(inDir_loc, "LPD_biotime_tropic.rds"))
coords     <- read_rds(paste0(inDir_cpc, "coords.rds"))
cpc_data   <- read_rds(paste0(inDir_cpc, "cpc_data.rds"))

locs_non <- LPD_non %>%
  distinct(Coordinate, Latitude, Longitude) %>%
  left_join(coords %>% select(Coordinate, lat_idx, lon_idx, grid_lat), by = "Coordinate")

locs_tropic <- LPD_tropic %>%
  distinct(Coordinate, Latitude, Longitude) %>%
  left_join(coords %>% select(Coordinate, lat_idx, lon_idx), by = "Coordinate")


# Add CPC 2022-2025
unique_cells <- bind_rows(
  locs_non    %>% distinct(lat_idx, lon_idx),
  locs_tropic %>% distinct(lat_idx, lon_idx)
) %>% distinct()

for (y in 2022:2025) {
  nc_tx <- nc_open(paste0(dataDir, "tmax/tmax.", y, ".nc"))
  nc_tn <- nc_open(paste0(dataDir, "tmin/tmin.", y, ".nc"))
  dates <- seq(as.Date(paste0(y, "-01-01")), by = "day", length.out = nc_tx$dim$time$len)
  tx <- ncvar_get(nc_tx, "tmax"); tn <- ncvar_get(nc_tn, "tmin")
  nc_close(nc_tx); nc_close(nc_tn)
  tx[tx < -9.96e36] <- NA; tn[tn < -9.96e36] <- NA
  cpc_data <- bind_rows(cpc_data,
    lapply(seq_len(nrow(unique_cells)), function(j)
      tibble(lat_idx = unique_cells$lat_idx[j],
             lon_idx = unique_cells$lon_idx[j],
             date    = dates,
             tmax    = as.numeric(tx[unique_cells$lon_idx[j], unique_cells$lat_idx[j], ]),
             tmin    = as.numeric(tn[unique_cells$lon_idx[j], unique_cells$lat_idx[j], ]))) %>%
    bind_rows())
  rm(tx, tn)
}
cpc_data <- cpc_data %>%
  filter(!(month(date) == 2 & day(date) == 29)) %>%
  arrange(lat_idx, lon_idx, date)

# Thresholds & baseline SD 
md_seq <- as.integer(format(seq(as.Date("1994-01-01"), as.Date("1994-12-31"), by = "day"), "%m%d"))
n_md   <- length(md_seq)
md_win <- lapply(seq_len(n_md), function(i) md_seq[((i - 1 + (-7:7)) %% n_md) + 1L])

thresholds <- cpc_data %>%
  group_by(lat_idx, lon_idx) %>%
  group_modify(function(df, ...) {
    df <- df %>% mutate(md = month(date) * 100L + day(date))
    b  <- df %>% filter(year(date) %in% 1980:2000)
    hw_tx <- cs_tx <- hw_tn <- cs_tn <- numeric(n_md)
    for (i in seq_len(n_md)) {
      m <- b$md %in% md_win[[i]]
      q_tx <- quantile(b$tmax[m], c(.1, .9), na.rm = TRUE)
      q_tn <- quantile(b$tmin[m], c(.1, .9), na.rm = TRUE)
      cs_tx[i] <- q_tx[1]; hw_tx[i] <- q_tx[2]
      cs_tn[i] <- q_tn[1]; hw_tn[i] <- q_tn[2]
    }
    tibble(md = md_seq, thr_tmax_hw = hw_tx, thr_tmax_cs = cs_tx,
           thr_tmin_hw = hw_tn, thr_tmin_cs = cs_tn)
  }) %>% ungroup()

# Monthly-SD baseline (KEY CHANGE).
baseline_sd <- cpc_data %>%
  filter(year(date) %in% 1980:2000) %>%
  mutate(yr = year(date), mo = month(date)) %>%
  group_by(lat_idx, lon_idx, yr, mo) %>%
  summarise(mx = mean(tmax), mn = mean(tmin), .groups = "drop") %>%
  group_by(lat_idx, lon_idx) %>%
  summarise(sd_tmax  = sd(mx),
            sd_tmin  = sd(mn),
            n_months = n(),
            .groups = "drop")

cat(sprintf("\nMonthly-SD baseline: %d cells, n_months range [%d, %d] (expected 252)\n",
            nrow(baseline_sd),
            min(baseline_sd$n_months), max(baseline_sd$n_months)))

# Add NEX grid indices.
nex_lat <- seq(-59.875, 89.875, by = .25)
nex_lon <- seq(.125, 359.875, by = .25)

add_nex_idx <- function(locs) {
  locs %>%
    mutate(lon360      = ifelse(Longitude < 0, Longitude + 360, Longitude),
           nex_lat_idx = sapply(Latitude, function(x) which.min(abs(nex_lat - x))),
           nex_lon_idx = sapply(lon360,   function(x) which.min(abs(nex_lon - x))))
}

locs_non    <- add_nex_idx(locs_non)
locs_tropic <- add_nex_idx(locs_tropic)

# Create event rate functions
flag3 <- function(x) {
  x <- ifelse(is.na(x), FALSE, x)
  r <- rle(x); r$values <- r$values & (r$lengths >= 3); inverse.rle(r)
}

# Non-tropic: 8 seasonal event + ΔAmax, ΔAmin
ev_rates_non <- function(daily_thr, glat, yrs, sd_tmax, sd_tmin) {
  ev <- daily_thr %>%
    mutate(hw_tx = flag3(tmax >= thr_tmax_hw), cs_tx = flag3(tmax <= thr_tmax_cs),
           hw_tn = flag3(tmin >= thr_tmin_hw), cs_tn = flag3(tmin <= thr_tmin_cs),
           yr    = year(date),
           seas  = case_when(
             glat > 0 & month(date) %in% c(6, 7, 8)  ~ "S",
             glat > 0 & month(date) %in% c(12, 1, 2) ~ "W",
             glat < 0 & month(date) %in% c(12, 1, 2) ~ "S",
             glat < 0 & month(date) %in% c(6, 7, 8)  ~ "W",
             TRUE ~ NA_character_)) %>%
    filter(!is.na(seas), yr %in% yrs) %>%
    group_by(yr, seas) %>%
    summarise(d_hw = any(hw_tx), d_cs = any(cs_tx),
              n_hw = any(hw_tn), n_cs = any(cs_tn), .groups = "drop") %>%
    pivot_wider(names_from = seas, values_from = c(d_hw, d_cs, n_hw, n_cs),
                names_glue = "{seas}{.value}") %>%
    rename(SDHW = Sd_hw, SDCS = Sd_cs, SNHW = Sn_hw, SNCS = Sn_cs,
           WDHW = Wd_hw, WDCS = Wd_cs, WNHW = Wn_hw, WNCS = Wn_cs)

  ann <- daily_thr %>%
    mutate(yr = year(date)) %>%
    group_by(yr) %>%
    summarise(mx = mean(tmax, na.rm = TRUE),
              mn = mean(tmin, na.rm = TRUE), .groups = "drop") %>%
    arrange(yr) %>%
    mutate(Amax = (mx - lag(mx, 4)) / sd_tmax / 4,
           Amin = (mn - lag(mn, 4)) / sd_tmin / 4)

  ev_cols <- c("SDHW", "SDCS", "WDHW", "WDCS", "SNHW", "SNCS", "WNHW", "WNCS")
  c(sapply(ev_cols, function(v) mean(ev[[v]], na.rm = TRUE)),
    Amax = mean(ann$Amax[ann$yr %in% yrs], na.rm = TRUE),
    Amin = mean(ann$Amin[ann$yr %in% yrs], na.rm = TRUE))
}

# Tropic: 4 annual event + ΔAmax, ΔAmin
ev_rates_tropic <- function(daily_thr, yrs, sd_tmax, sd_tmin) {
  ev <- daily_thr %>%
    mutate(hw_tx = flag3(tmax >= thr_tmax_hw), cs_tx = flag3(tmax <= thr_tmax_cs),
           hw_tn = flag3(tmin >= thr_tmin_hw), cs_tn = flag3(tmin <= thr_tmin_cs),
           yr    = year(date)) %>%
    filter(yr %in% yrs) %>%
    group_by(yr) %>%
    summarise(DHW = any(hw_tx), DCS = any(cs_tx),
              NHW = any(hw_tn), NCS = any(cs_tn), .groups = "drop")

  ann <- daily_thr %>%
    mutate(yr = year(date)) %>%
    group_by(yr) %>%
    summarise(mx = mean(tmax, na.rm = TRUE),
              mn = mean(tmin, na.rm = TRUE), .groups = "drop") %>%
    arrange(yr) %>%
    mutate(Amax = (mx - lag(mx, 4)) / sd_tmax / 4,
           Amin = (mn - lag(mn, 4)) / sd_tmin / 4)

  ev_cols <- c("DHW", "DCS", "NHW", "NCS")
  c(sapply(ev_cols, function(v) mean(ev[[v]], na.rm = TRUE)),
    Amax = mean(ann$Amax[ann$yr %in% yrs], na.rm = TRUE),
    Amin = mean(ann$Amin[ann$yr %in% yrs], na.rm = TRUE))
}

# Compute present and future predictors 
gcms      <- c("GFDL-ESM4", "MRI-ESM2-0", "CanESM5")
scenarios <- c("ssp126", "ssp245", "ssp370", "ssp585")
ev_cols_non    <- c("SDHW", "SDCS", "WDHW", "WDCS", "SNHW", "SNCS", "WNHW", "WNCS", "Amax", "Amin")
ev_cols_tropic <- c("DHW", "DCS", "NHW", "NCS", "Amax", "Amin")

all_res_non    <- list()
all_res_tropic <- list()

for (sc in c("current", scenarios)) {
  cat(sprintf("\nProcessing %s ...\n", sc))

  yrs <- if (sc == "current") 2006:2025 else 2031:2050

  gcm_list <- if (sc == "current") {
    list(cpc_data)
  } else {
    lapply(paste0(inDir_future, "ms_", gcms, "_", sc, ".rds"), read_rds)
  }
  lat_col <- if (sc == "current") "lat_idx"     else "nex_lat_idx"
  lon_col <- if (sc == "current") "lon_idx"     else "nex_lon_idx"

  # Non-tropic: compute event rates per GCM then average
  gcm_mats_non <- lapply(gcm_list, function(gcm_data) {
    mat <- matrix(NA, nrow = nrow(locs_non), ncol = length(ev_cols_non),
                  dimnames = list(NULL, ev_cols_non))
    for (i in seq_len(nrow(locs_non))) {
      loc    <- locs_non[i, ]
      sd_row <- baseline_sd %>% filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx)
      if (nrow(sd_row) == 0) next
      thr_loc <- thresholds %>%
        filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx) %>%
        select(md, starts_with("thr"))
      daily <- gcm_data %>% filter(.data[[lat_col]] == loc[[lat_col]],
                                   .data[[lon_col]] == loc[[lon_col]])
      if (nrow(daily) == 0 || all(is.na(daily$tmax))) next
      daily_thr <- daily %>%
        mutate(md = month(date) * 100L + day(date)) %>%
        left_join(thr_loc, by = "md")
      mat[i, ] <- ev_rates_non(daily_thr, loc$grid_lat, yrs, sd_row$sd_tmax, sd_row$sd_tmin)
    }
    mat
  })
  all_res_non[[sc]] <- Reduce("+", gcm_mats_non) / length(gcm_mats_non)

  # Tropic: compute event rates per GCM then average
  gcm_mats_tropic <- lapply(gcm_list, function(gcm_data) {
    mat <- matrix(NA, nrow = nrow(locs_tropic), ncol = length(ev_cols_tropic),
                  dimnames = list(NULL, ev_cols_tropic))
    for (i in seq_len(nrow(locs_tropic))) {
      loc    <- locs_tropic[i, ]
      sd_row <- baseline_sd %>% filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx)
      if (nrow(sd_row) == 0) next
      thr_loc <- thresholds %>%
        filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx) %>%
        select(md, starts_with("thr"))
      daily <- gcm_data %>% filter(.data[[lat_col]] == loc[[lat_col]],
                                   .data[[lon_col]] == loc[[lon_col]])
      if (nrow(daily) == 0 || all(is.na(daily$tmax))) next
      daily_thr <- daily %>%
        mutate(md = month(date) * 100L + day(date)) %>%
        left_join(thr_loc, by = "md")
      mat[i, ] <- ev_rates_tropic(daily_thr, yrs, sd_row$sd_tmax, sd_row$sd_tmin)
    }
    mat
  })
  all_res_tropic[[sc]] <- Reduce("+", gcm_mats_tropic) / length(gcm_mats_tropic)
}

# Summarise, print and save results
summarise_res <- function(all_res, ev_cols, scenarios) {
  bind_rows(
    lapply(names(all_res), function(sc)
      as_tibble(all_res[[sc]]) %>% mutate(scenario = sc))
  ) %>%
    group_by(scenario) %>%
    summarise(across(all_of(ev_cols), ~ mean(.x, na.rm = TRUE))) %>%
    mutate(scenario = factor(scenario, levels = c("current", scenarios))) %>%
    arrange(scenario) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))
}

result_non    <- summarise_res(all_res_non,    ev_cols_non,    scenarios)
result_tropic <- summarise_res(all_res_tropic, ev_cols_tropic, scenarios)

cat("\n\n=== Non-tropic: mean predictor values (present / future) ===\n")
print(result_non, n = Inf)

cat("\n=== Non-tropic: change (future - current) ===\n")
cur_non <- result_non %>% filter(scenario == "current") %>%
  select(all_of(ev_cols_non)) %>% unlist()
result_non %>%
  filter(scenario != "current") %>%
  mutate(across(all_of(ev_cols_non), ~ round(.x - cur_non[[cur_column()]], 3))) %>%
  print(n = Inf)

cat("\n\n=== Tropic: mean predictor values (present / future) ===\n")
print(result_tropic, n = Inf)

cat("\n=== Tropic: change (future - current) ===\n")
cur_tropic <- result_tropic %>% filter(scenario == "current") %>%
  select(all_of(ev_cols_tropic)) %>% unlist()
result_tropic %>%
  filter(scenario != "current") %>%
  mutate(across(all_of(ev_cols_tropic), ~ round(.x - cur_tropic[[cur_column()]], 3))) %>%
  print(n = Inf)

# Save prepared data & clean up.
write_csv(result_non,    paste0(outDir, "predictor_comparison_non.csv"))
write_csv(result_tropic, paste0(outDir, "predictor_comparison_tropic.csv"))

t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
