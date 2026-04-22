##%######################################################%##
#                                                          #
####         Calcutate ΔAmax and ΔAmin                  ####
#                                                          #
##%######################################################%##

# This script calculates ΔAmax and ΔAmin for every location on the dataset (i.e., LPD_biotime).

# Directories.
dataDir <- "0_data/"
inDir <- "1_refine_reptile_population_time_series/"
outDir <- "2_calculate_amax_amin/"

if(!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir,"log.txt"))

t.start <- Sys.time()

print(t.start)

# Load required libraries.
library(tidyverse)
library(ncdf4)

sessionInfo()

# Read in LPD_biotime.
LPD_biotime <- read_rds(paste0(inDir, "LPD_biotime.rds"))

# Identify distinct coordinates in LPD_biotime. 
LPD_biotime <- LPD_biotime %>%
  group_by(Latitude, Longitude) %>%
  mutate(Coordinate = cur_group_id()) %>%
  ungroup() %>%
  relocate(Coordinate, .before = Latitude)

# Climate data available from 1979 onwards; remove records requiring earlier data.
LPD_biotime <- LPD_biotime %>%
  filter(Year >= 1983) 


# CPC Global Unified Temperature: grid match & retrieval.

# CPC grid parameters (0.5 x 0.5 degree).
cpc_lat <- seq(89.75, -89.75, by = -0.5)
cpc_lon <- seq(0.25, 359.75, by = 0.5)
cpc_years <- 1979:2021
download_base <- "https://downloads.psl.noaa.gov/Datasets/cpc_global_temp/"
tmax_dir <- paste0(dataDir, "tmax/")
tmin_dir <- paste0(dataDir, "tmin/")
if (!dir.exists(tmax_dir)) dir.create(tmax_dir)
if (!dir.exists(tmin_dir)) dir.create(tmin_dir)

# Download CPC NetCDF files (skip if already present).
options(timeout = 300)
for (var in c("tmax", "tmin")) {
  var_dir <- paste0(dataDir, var, "/")
  for (y in cpc_years) {
    fname <- paste0(var, ".", y, ".nc")
    fpath <- paste0(var_dir, fname)
    if (!file.exists(fpath)) {
      cat(sprintf("  Downloading %s ...\n", fname))
      download.file(paste0(download_base, fname), fpath, mode = "wb", quiet = TRUE)
    }
  }
}
cat("All CPC files ready.\n")

# Transform LPD_biotime coordinates to CPC grid cells.
coords <- LPD_biotime %>%
  distinct(Coordinate, Latitude, Longitude) %>%
  mutate(
    lon360 = ifelse(Longitude < 0, Longitude + 360, Longitude),
    lat_idx = sapply(Latitude, function(x) which.min(abs(cpc_lat - x))),
    lon_idx = sapply(lon360, function(x) which.min(abs(cpc_lon - x))),
    grid_lat = cpc_lat[lat_idx],
    grid_lon = cpc_lon[lon_idx]
  )

# Build land mask & validate grid cells.
# Read one time slice (Jul 13; My birth day) from every year.
# A cell is "land" only if it has valid data in ALL years.
cat("Building land mask...\n")
land_mask <- matrix(TRUE, nrow = 720, ncol = 360)  # [lon, lat]

for (y in cpc_years) {
  jul13_idx <- as.integer(as.Date(paste0(y, "-07-13")) - as.Date(paste0(y, "-01-01"))) + 1L
  cat(sprintf("  Checking %d (day %d)\n", y, jul13_idx))
  nc <- nc_open(paste0(tmax_dir, "tmax.", y, ".nc"))
  slice <- ncvar_get(nc, "tmax", start = c(1, 1, jul13_idx), count = c(-1, -1, 1))
  nc_close(nc)
  land_mask <- land_mask & (!is.na(slice) & slice > -9.96e+36)
}

# Validate each coordinate's grid cell.
# If ocean, reassign to the nearest adjacent land cell (N/S/E/W).
# If no adjacent land cell exists (e.g., remote island), drop the coordinate.
cat("Validating grid assignments...\n")
coords$reassigned <- FALSE
coords$valid <- TRUE

for (i in 1:nrow(coords)) {
  if (land_mask[coords$lon_idx[i], coords$lat_idx[i]]) next

  adj <- tibble(
    adj_lat_idx = coords$lat_idx[i] + c(-1, 1, 0, 0),
    adj_lon_idx = coords$lon_idx[i] + c(0, 0, 1, -1)
  ) %>%
    filter(adj_lat_idx >= 1, adj_lat_idx <= 360,
           adj_lon_idx >= 1, adj_lon_idx <= 720) %>%
    mutate(
      dist = sqrt((coords$Latitude[i] - cpc_lat[adj_lat_idx])^2 +
                  (coords$lon360[i] - cpc_lon[adj_lon_idx])^2)
    ) %>%
    arrange(dist)

  found <- FALSE
  for (j in 1:nrow(adj)) {
    if (land_mask[adj$adj_lon_idx[j], adj$adj_lat_idx[j]]) {
      coords$lat_idx[i] <- adj$adj_lat_idx[j]
      coords$lon_idx[i] <- adj$adj_lon_idx[j]
      coords$grid_lat[i] <- cpc_lat[adj$adj_lat_idx[j]]
      coords$grid_lon[i] <- cpc_lon[adj$adj_lon_idx[j]]
      coords$reassigned[i] <- TRUE
      found <- TRUE
      break
    }
  }
  if (!found) coords$valid[i] <- FALSE
}

dropped_coords <- coords %>% filter(!valid)
coords <- coords %>% filter(valid) %>% select(-valid)

cat(sprintf("  Valid: %d | Reassigned: %d | Dropped: %d\n",
            nrow(coords), sum(coords$reassigned), nrow(dropped_coords)))


# Read tmax & tmin from local NetCDF files.
unique_cells <- coords %>% distinct(lat_idx, lon_idx)
cat(sprintf("Reading CPC data for %d unique grid cells across %d years...\n",
            nrow(unique_cells), length(cpc_years)))

cpc_list <- vector("list", length(cpc_years))

for (yi in seq_along(cpc_years)) {
  y <- cpc_years[yi]
  cat(sprintf("[%02d/%d] %d ... ", yi, length(cpc_years), y))

  nc_tmax <- nc_open(paste0(tmax_dir, "tmax.", y, ".nc"))
  nc_tmin <- nc_open(paste0(tmin_dir, "tmin.", y, ".nc"))
  ndays <- nc_tmax$dim$time$len
  dates <- seq(as.Date(paste0(y, "-01-01")), by = "day", length.out = ndays)

  # Read entire grid at once from local file, then subset in R.
  tmax_all <- ncvar_get(nc_tmax, "tmax")
  tmin_all <- ncvar_get(nc_tmin, "tmin")
  nc_close(nc_tmax)
  nc_close(nc_tmin)

  tmax_all[tmax_all < -9.96e+36] <- NA
  tmin_all[tmin_all < -9.96e+36] <- NA

  year_list <- vector("list", nrow(unique_cells))

  for (j in 1:nrow(unique_cells)) {
    year_list[[j]] <- tibble(
      lat_idx = unique_cells$lat_idx[j],
      lon_idx = unique_cells$lon_idx[j],
      date = dates,
      tmax = as.numeric(tmax_all[unique_cells$lon_idx[j], unique_cells$lat_idx[j], ]),
      tmin = as.numeric(tmin_all[unique_cells$lon_idx[j], unique_cells$lat_idx[j], ])
    )
  }

  cpc_list[[yi]] <- bind_rows(year_list)
  cat("done\n")

  rm(tmax_all, tmin_all)
}

cpc_data <- bind_rows(cpc_list)

# Remove Feb 29 (leap days).
cpc_data <- cpc_data %>%
  filter(!(month(date) == 2 & day(date) == 29))


# Official missing dates from website (24 dates, yyyymmdd).
official_missing <- as.Date(c(
  "1981-01-01", "1981-01-02",
  "1983-04-26", "1983-04-27", "1983-04-28", "1983-04-29", "1983-04-30",
  "1984-01-07",
  "1985-01-01", "1985-01-07", "1985-01-08", "1985-01-12", "1985-01-13",
  "1985-01-16", "1985-01-19", "1985-02-06", "1985-07-17", "1985-08-10",
  "1986-01-04", "1986-03-28", "1986-09-20", "1986-11-14", "1986-11-21",
  "1992-07-31"
))

# Check missing-dates.
cat("\n=== Missing-data diagnostic (pre-imputation) ===\n")

missing_rows <- cpc_data %>% filter(is.na(tmax) | is.na(tmin))
na_tmax <- sum(is.na(missing_rows$tmax))
na_tmin <- sum(is.na(missing_rows$tmin))
official_tmax <- sum(is.na(missing_rows$tmax) & (missing_rows$date %in% official_missing))
official_tmin <- sum(is.na(missing_rows$tmin) & (missing_rows$date %in% official_missing))
extra_tmax <- na_tmax - official_tmax
extra_tmin <- na_tmin - official_tmin

cat(sprintf("  NAs -- tmax: %d (official: %d, additional: %d)\n",
            na_tmax, official_tmax, extra_tmax))
cat(sprintf("  NAs -- tmin: %d (official: %d, additional: %d)\n",
            na_tmin, official_tmin, extra_tmin))

additional_dates <- missing_rows %>%
  filter(!(date %in% official_missing)) %>%
  distinct(date) %>%
  arrange(date) %>%
  pull(date)

if (length(additional_dates) > 0) {
  gap    <- as.integer(c(1, diff(additional_dates)))
  run_id <- cumsum(gap != 1)
  run_len <- tapply(additional_dates, run_id, length)
  run_start <- as.Date(tapply(additional_dates, run_id, min), origin = "1970-01-01")
  run_end   <- as.Date(tapply(additional_dates, run_id, max), origin = "1970-01-01")
  longest <- which.max(run_len)
  cat(sprintf("  Longest additional-only run: %d day(s) from %s to %s\n",
              run_len[longest], run_start[longest], run_end[longest]))
} else {
  cat("  No additional missing beyond official dates.\n")
}
cat("=== End diagnostic ===\n\n")


# Linear imputation for missing dates.
cat("Applying linear imputation for 24 official missing dates...\n")

cpc_data <- cpc_data %>%
  group_by(lat_idx, lon_idx) %>%
  arrange(date) %>%
  mutate(
    tmax = approx(as.numeric(date[!is.na(tmax)]), tmax[!is.na(tmax)],
                  xout = as.numeric(date), rule = 2)$y,
    tmin = approx(as.numeric(date[!is.na(tmin)]), tmin[!is.na(tmin)],
                  xout = as.numeric(date), rule = 2)$y
  ) %>%
  ungroup()


# Calculate ΔAmax and ΔAmin.

# Annual mean tmax/tmin per grid cell.
annual_means <- cpc_data %>%
  mutate(year = year(date)) %>%
  group_by(lat_idx, lon_idx, year) %>%
  summarise(
    mean_tmax = mean(tmax, na.rm = TRUE),
    mean_tmin = mean(tmin, na.rm = TRUE),
    .groups = "drop"
  )

# Baseline period (1980-1999): mean and SD of annual means.
baseline <- annual_means %>%
  filter(year >= 1980, year <= 1999) %>%
  group_by(lat_idx, lon_idx) %>%
  summarise(
    baseline_mean_tmax = mean(mean_tmax),
    baseline_sd_tmax = sd(mean_tmax),
    baseline_mean_tmin = mean(mean_tmin),
    baseline_sd_tmin = sd(mean_tmin),
    .groups = "drop"
  )

# Join grid info to LPD_biotime.
LPD_biotime <- LPD_biotime %>%
  left_join(coords %>% select(Coordinate, lat_idx, lon_idx), by = "Coordinate")

# Join annual mean for Year (2nd year of consecutive pair).
LPD_biotime <- LPD_biotime %>%
  left_join(annual_means, by = c("lat_idx", "lon_idx", "Year" = "year")) %>%
  rename(mean_tmax_now = mean_tmax, mean_tmin_now = mean_tmin)

# Join annual mean for Year - 4.
LPD_biotime <- LPD_biotime %>%
  mutate(year_minus4 = Year - 4L) %>%
  left_join(annual_means, by = c("lat_idx", "lon_idx", "year_minus4" = "year")) %>%
  rename(mean_tmax_prev = mean_tmax, mean_tmin_prev = mean_tmin) %>%
  select(-year_minus4)

# Join baseline SD.
LPD_biotime <- LPD_biotime %>%
  left_join(baseline %>% select(lat_idx, lon_idx, baseline_sd_tmax, baseline_sd_tmin),
            by = c("lat_idx", "lon_idx"))

# ΔAmax = (mean_tmax_Year - mean_tmax_(Year-4)) / SD / 4.
# ΔAmin = (mean_tmin_Year - mean_tmin_(Year-4)) / SD / 4.
LPD_biotime <- LPD_biotime %>%
  mutate(
    ΔAmax = (mean_tmax_now - mean_tmax_prev) / baseline_sd_tmax / 4,
    ΔAmin = (mean_tmin_now - mean_tmin_prev) / baseline_sd_tmin / 4
  ) %>%
  select(-mean_tmax_now, -mean_tmin_now, -mean_tmax_prev, -mean_tmin_prev,
         -baseline_sd_tmax, -baseline_sd_tmin, -lat_idx, -lon_idx) %>%
  filter(!is.na(ΔAmax), !is.na(ΔAmin))

# Save prepared data & clean up.
saveRDS(object = LPD_biotime, file = paste0(outDir, "LPD_biotime.rds"))
saveRDS(object = coords,   file = paste0(outDir, "coords.rds"))
saveRDS(object = cpc_data, file = paste0(outDir, "cpc_data.rds"))

t.end <- Sys.time()

print(round(t.end - t.start,0))

sink()

rm(list = ls())



























