##%######################################################%##
#                                                          #
####          Delta-adjusted future climate              ####
#                                                          #
##%######################################################%##

# This script builds monthly delta-change factors for future climate.
# For each model x scenario, the GCM monthly mean of a future month (2026-2050)
# is compared with the matching month 25 years earlier (2001-2025). The resulting
# monthly differences are later added to observed CPC daily temperatures, so that
# future series keep observed day-to-day variability but carry the GCM change signal.


# Directories.
dataDir   <- "0_data/"
inDir_loc <- "5_extract_species_diel_pattern/"
inDir_cpc <- "2_calculate_amax_amin/"
outDir    <- "10_delta_future_climate/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(ncdf4)
library(lubridate)
library(furrr)

sessionInfo()

# Read required data.
LPD_biotime_non    <- read_rds(paste0(inDir_loc, "LPD_biotime_non.rds"))
LPD_biotime_tropic <- read_rds(paste0(inDir_loc, "LPD_biotime_tropic.rds"))
coords             <- read_rds(paste0(inDir_cpc, "coords.rds"))
cpc_data           <- read_rds(paste0(inDir_cpc, "cpc_data.rds"))

# Locations to project.
locs <- bind_rows(
  LPD_biotime_non    %>% distinct(Coordinate, Latitude, Longitude),
  LPD_biotime_tropic %>% distinct(Coordinate, Latitude, Longitude)
) %>%
  distinct(Coordinate, Latitude, Longitude) %>%
  mutate(region = if_else(abs(Latitude) >= 23.5, "non", "tropic")) %>%
  left_join(coords %>% select(Coordinate, lat_idx, lon_idx, grid_lat, grid_lon),
            by = "Coordinate")

# Match each location to the nearest NEX-GDDP 0.25 deg grid cell.
nex_lat <- seq(-59.875, 89.875, by = 0.25)
nex_lon <- seq(0.125, 359.875, by = 0.25)

locs <- locs %>%
  mutate(
    lon360      = ifelse(Longitude < 0, Longitude + 360, Longitude),
    nex_lat_idx = sapply(Latitude, function(x) which.min(abs(nex_lat - x))),
    nex_lon_idx = sapply(lon360,   function(x) which.min(abs(nex_lon - x)))
  )

nex_unique <- locs %>% distinct(nex_lat_idx, nex_lon_idx)

# Extend CPC tmax/tmin downloads until 2025 if required (script 2 covered 1979-2021).
cpc_extra_years <- 2022:2025
download_base   <- "https://downloads.psl.noaa.gov/Datasets/cpc_global_temp/"
tmax_dir <- paste0(dataDir, "tmax/")
tmin_dir <- paste0(dataDir, "tmin/")

options(timeout = 600)
for (var in c("tmax", "tmin")) {
  var_dir <- paste0(dataDir, var, "/")
  for (y in cpc_extra_years) {
    fname <- paste0(var, ".", y, ".nc")
    fpath <- paste0(var_dir, fname)
    if (!file.exists(fpath)) {
      cat(sprintf("  Downloading %s ...\n", fname))
      download.file(paste0(download_base, fname), fpath, mode = "wb", quiet = TRUE)
    }
  }
}
cat("CPC files (2022-2025) ready.\n")

# Append CPC 2022-2025 to cpc_data for unique location grid cells.
unique_cpc_cells <- locs %>% distinct(lat_idx, lon_idx)
cpc_extra_list <- vector("list", length(cpc_extra_years))

for (yi in seq_along(cpc_extra_years)) {
  y <- cpc_extra_years[yi]
  cat(sprintf("  Reading CPC %d ... ", y))
  nc_tmax <- nc_open(paste0(tmax_dir, "tmax.", y, ".nc"))
  nc_tmin <- nc_open(paste0(tmin_dir, "tmin.", y, ".nc"))
  ndays <- nc_tmax$dim$time$len
  dates <- seq(as.Date(paste0(y, "-01-01")), by = "day", length.out = ndays)

  tmax_all <- ncvar_get(nc_tmax, "tmax")
  tmin_all <- ncvar_get(nc_tmin, "tmin")
  nc_close(nc_tmax); nc_close(nc_tmin)
  tmax_all[tmax_all < -9.96e+36] <- NA
  tmin_all[tmin_all < -9.96e+36] <- NA

  year_list <- vector("list", nrow(unique_cpc_cells))
  for (j in seq_len(nrow(unique_cpc_cells))) {
    year_list[[j]] <- tibble(
      lat_idx = unique_cpc_cells$lat_idx[j],
      lon_idx = unique_cpc_cells$lon_idx[j],
      date    = dates,
      tmax    = as.numeric(tmax_all[unique_cpc_cells$lon_idx[j], unique_cpc_cells$lat_idx[j], ]),
      tmin    = as.numeric(tmin_all[unique_cpc_cells$lon_idx[j], unique_cpc_cells$lat_idx[j], ])
    )
  }
  cpc_extra_list[[yi]] <- bind_rows(year_list)
  rm(tmax_all, tmin_all)
  cat("done\n")
}

cpc_data <- bind_rows(cpc_data, bind_rows(cpc_extra_list)) %>%
  filter(!(month(date) == 2 & day(date) == 29)) %>%
  arrange(lat_idx, lon_idx, date)

rm(cpc_extra_list)

# Later scripts read this extended series instead of rebuilding it.
saveRDS(cpc_data, file = paste0(outDir, "cpc_data_ext.rds"))
saveRDS(locs,     file = paste0(outDir, "locs.rds"))

# NEX-GDDP online retrieval setup (AWS S3 mirror; download per-file then read locally).
nex_base <- "https://nex-gddp-cmip6.s3.us-west-2.amazonaws.com/NEX-GDDP-CMIP6/"

nex_models <- tibble(
  model       = c("GFDL-ESM4", "MRI-ESM2-0", "CanESM5"),
  realization = c("r1i1p1f1",  "r1i1p1f1",   "r1i1p1f1"),
  grid        = c("gr1",       "gn",         "gn")
)

scenarios <- c("ssp126", "ssp245", "ssp370", "ssp585")

# The base window is mapped forward by 25 years: 2001-01 -> 2026-01, ..., 2025-12 -> 2050-12.
# It starts 4 years before the first projected transition (2031) so that the five-year
# windows used for dAmax and dAmin are complete from the first projected year.
base_years  <- 2001:2025
year_offset <- 25L

# NEX-GDDP historical runs end in 2014, so the required years span two experiments.
hist_years <- 2001:2014
ssp_years  <- 2015:2050

# Download one model/experiment/year/variable .nc and extract data at population cells.
read_nex_year <- function(model_row, experiment, year, var, cells) {
  url <- sprintf("%s%s/%s/%s/%s/%s_day_%s_%s_%s_%s_%d_v2.0.nc",
                 nex_base, model_row$model, experiment, model_row$realization,
                 var, var, model_row$model, experiment, model_row$realization,
                 model_row$grid, year)

  tmp <- tempfile(fileext = ".nc")
  on.exit(unlink(tmp), add = TRUE)
  options(timeout = 600)
  download.file(url, tmp, mode = "wb", quiet = TRUE)

  nc <- nc_open(tmp)
  ndays <- nc$dim$time$len

  # NEX-GDDP-CMIP6 stores the data in a form that is hard to read, so each day
  # has to be given a date first. Some GCMs have leap days and some do not;
  # assign the dates accordingly.
  cal       <- ncatt_get(nc, "time", "calendar")$value
  gregorian <- seq(as.Date(paste0(year, "-01-01")),
                   as.Date(paste0(year, "-12-31")), by = "day")
  dates     <- if (cal %in% c("365_day", "noleap")) {
    gregorian[format(gregorian, "%m%d") != "0229"]
  } else {
    gregorian
  }
  stopifnot(length(dates) == ndays)

  # Chunks are 1 day slice from NetCDF files.
  # Read the whole year data at once and index in R instead.
  arr <- ncvar_get(nc, var)
  arr[arr < -1e30] <- NA # Change missing value into NA
  arr <- arr - 273.15 # Kelvin -> celsius
  nc_close(nc)

  out_list <- vector("list", nrow(cells))
  for (j in seq_len(nrow(cells))) {
    out_list[[j]] <- tibble(
      nex_lat_idx = cells$nex_lat_idx[j],
      nex_lon_idx = cells$nex_lon_idx[j],
      date        = dates,
      value       = as.numeric(arr[cells$nex_lon_idx[j], cells$nex_lat_idx[j], ])
    )
  }
  rm(arr); gc()
  bind_rows(out_list) %>% rename(!!var := value)
}

# Only monthly means are needed from the GCMs; daily resolution comes from CPC.
nex_monthly <- function(model_row, experiment, years) {
  yr_list <- vector("list", length(years))
  for (yi in seq_along(years)) {
    y <- years[yi]
    cat(sprintf("    %s %s %d ... ", model_row$model, experiment, y))
    tx <- read_nex_year(model_row, experiment, y, "tasmax", nex_unique)
    tn <- read_nex_year(model_row, experiment, y, "tasmin", nex_unique)
    yr_list[[yi]] <- tx %>%
      inner_join(tn, by = c("nex_lat_idx", "nex_lon_idx", "date")) %>%
      filter(!(month(date) == 2 & day(date) == 29)) %>%
      mutate(year = year(date), month = month(date)) %>%
      group_by(nex_lat_idx, nex_lon_idx, year, month) %>%
      summarise(gcm_tmax = mean(tasmax, na.rm = TRUE),
                gcm_tmin = mean(tasmin, na.rm = TRUE),
                .groups  = "drop")
    cat("done\n")
  }
  bind_rows(yr_list)
}

# Monthly means are cached per model x experiment. Missing years are downloaded and
# appended, so a first run builds the cache from nothing while an existing cache is
# extended rather than refetched.
cache_path <- function(model, experiment)
  paste0(outDir, "mm_", model, "_", experiment, ".rds")

read_cache <- function(model, experiment) {
  p <- cache_path(model, experiment)
  if (file.exists(p)) {
    read_rds(p)
  } else {
    tibble(nex_lat_idx = integer(), nex_lon_idx = integer(),
           year = integer(), month = integer(),
           gcm_tmax = double(), gcm_tmin = double())
  }
}

write_cache <- function(model, experiment, have, new) {
  bind_rows(have, new) %>%
    arrange(nex_lat_idx, nex_lon_idx, year, month) %>%
    saveRDS(file = cache_path(model, experiment))
}

ensure_years <- function(mi, experiment, years) {
  model   <- nex_models$model[mi]
  have    <- read_cache(model, experiment)
  missing <- setdiff(years, unique(have$year))

  if (length(missing) == 0) {
    cat(sprintf("    cached: %s %s (%d years)\n", model, experiment, length(years)))
  } else {
    cat(sprintf("    %s %s: downloading %d of %d year(s)\n",
                model, experiment, length(missing), length(years)))
    write_cache(model, experiment, have,
                nex_monthly(nex_models[mi, ], experiment, sort(missing)))
  }
}

cat("\n=== GCM monthly means ===\n")

plan(multisession, workers = nrow(nex_models))
future_walk(seq_len(nrow(nex_models)), ~ ensure_years(.x, "historical", hist_years),
            .options  = furrr_options(seed = TRUE,
                                      packages = c("ncdf4", "tidyverse", "lubridate")),
            .progress = TRUE)
plan(sequential)

for (sc in scenarios) {
  plan(multisession, workers = nrow(nex_models))
  future_walk(seq_len(nrow(nex_models)), ~ ensure_years(.x, sc, ssp_years),
              .options  = furrr_options(seed = TRUE,
                                        packages = c("ncdf4", "tidyverse", "lubridate")),
              .progress = TRUE)
  plan(sequential)
}

# Monthly deltas: future month minus the matching month 25 years earlier.
build_deltas <- function(scenario) {
  mm <- map_dfr(seq_len(nrow(nex_models)), function(mi) {
    model <- nex_models$model[mi]
    bind_rows(read_cache(model, "historical"),
              read_cache(model, scenario)) %>%
      mutate(model = model)
  })

  past <- mm %>%
    filter(year %in% base_years) %>%
    rename(past_tmax = gcm_tmax, past_tmin = gcm_tmin)

  future <- mm %>%
    filter(year %in% (base_years + year_offset)) %>%
    mutate(year = year - year_offset) %>%
    rename(fut_tmax = gcm_tmax, fut_tmin = gcm_tmin)

  inner_join(past, future,
             by = c("model", "nex_lat_idx", "nex_lon_idx", "year", "month")) %>%
    transmute(model, scenario,
              nex_lat_idx, nex_lon_idx,
              base_year = year, month,
              d_tmax = fut_tmax - past_tmax,
              d_tmin = fut_tmin - past_tmin)
}

deltas <- map_dfr(scenarios, build_deltas)

# NEX-GDDP covers land only, so a location whose nearest grid cell falls on water has
# no data. Those cells are dropped and the affected locations are excluded from the
# projections, as in the previous projection script.
na_cells <- deltas %>%
  filter(is.na(d_tmax) | is.na(d_tmin)) %>%
  distinct(nex_lat_idx, nex_lon_idx)

dropped_locs <- locs %>% semi_join(na_cells, by = c("nex_lat_idx", "nex_lon_idx"))

if (nrow(na_cells) > 0) {
  cat(sprintf("\nDropping %d location(s) on NEX-GDDP water cells:\n", nrow(dropped_locs)))
  print(dropped_locs %>% select(Coordinate, Latitude, Longitude, region))
  deltas <- deltas %>% anti_join(na_cells, by = c("nex_lat_idx", "nex_lon_idx"))
}

saveRDS(dropped_locs, file = paste0(outDir, "dropped_locs.rds"))

# Every model x scenario x cell needs one delta for every month of the base window.
expected_n <- length(base_years) * 12
n_per_cell <- deltas %>% count(model, scenario, nex_lat_idx, nex_lon_idx)

stopifnot(!anyNA(deltas$d_tmax), !anyNA(deltas$d_tmin))
stopifnot(all(n_per_cell$n == expected_n))
stopifnot(nrow(distinct(deltas, nex_lat_idx, nex_lon_idx)) ==
            nrow(nex_unique) - nrow(na_cells))

cat(sprintf("\nDeltas built: %d rows (%d months per model x scenario x cell)\n",
            nrow(deltas), expected_n))

delta_summary <- deltas %>%
  group_by(scenario, model) %>%
  summarise(mean_d_tmax = mean(d_tmax), min_d_tmax = min(d_tmax), max_d_tmax = max(d_tmax),
            mean_d_tmin = mean(d_tmin), min_d_tmin = min(d_tmin), max_d_tmin = max(d_tmin),
            .groups = "drop")

cat("\n=== Monthly delta summary (degC) ===\n")
print(delta_summary, width = Inf, n = Inf)

saveRDS(deltas, file = paste0(outDir, "deltas.rds"))
write_csv(delta_summary, paste0(outDir, "delta_summary.csv"))


# Clean up.
t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
