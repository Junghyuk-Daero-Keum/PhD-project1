##%######################################################%##
#                                                          #
####         Calcutate ΔAmax and ΔAmin                  ####
#                                                          #
##%######################################################%##

# This script takes the Living Planet Index (hereafter LPD) and the BioTIME database, selects those entries for
# reptiles, and organises the data for analyses.

# Directories
dataDir <- "0_data/"
inDir <- "1_refine_reptile_population_time_series/"
outDir <- "2_calculate_amax_amin/"

if(!dir.exists(outDir)) dir.create(outDir)

# sink(paste0(outDir,"log.txt"))

t.start <- Sys.time()

print(t.start)

# Load required libraries
library(tidyverse)
library(ncdf4)

sessionInfo()

# Read in LPD_biotime
LPD_biotime <- read_rds(paste0(inDir, "LPD_biotime.rds"))

# Identify distinct coordinates in LPD_biotime 
LPD_biotime <- LPD_biotime %>%
  group_by(Latitude, Longitude) %>%
  mutate(Coordinate = cur_group_id()) %>%
  ungroup() %>%
  relocate(Coordinate, .before = Latitude)

# Climate data available from 1979 onwards; remove records requiring earlier data
LPD_biotime <- LPD_biotime %>%
  filter(Year >= 1983) 


# CPC Global Unified Temperature: grid match & retrieval

# CPC grid parameters (0.5 x 0.5 degree)
# Lat: 89.75N to 89.75S (360 points), Lon: 0.25E to 359.75E (720 points)
cpc_lat <- seq(89.75, -89.75, by = -0.5)
cpc_lon <- seq(0.25, 359.75, by = 0.5)
cpc_years <- 1979:2022

opendap_base <- "https://psl.noaa.gov/thredds/dodsC/Datasets/cpc_global_temp/"

# Official missing dates (24 dates, yyyymmdd)
# Source: https://psl.noaa.gov/data/gridded/data.cpc.globaltemp.html
official_missing <- as.Date(c(
  "1981-01-01", "1981-01-02",
  "1983-04-26", "1983-04-27", "1983-04-28", "1983-04-29", "1983-04-30",
  "1984-01-07",
  "1985-01-01", "1985-01-07", "1985-01-08", "1985-01-12", "1985-01-13",
  "1985-01-16", "1985-01-19", "1985-02-06", "1985-07-17", "1985-08-10",
  "1986-01-04", "1986-03-28", "1986-09-20", "1986-11-14", "1986-11-21",
  "1992-07-31"
))

# Transform LPD_biotime coordinates to CPC grid cells
coords <- LPD_biotime %>%
  distinct(Coordinate, Latitude, Longitude) %>%
  mutate(
    lon360 = ifelse(Longitude < 0, Longitude + 360, Longitude),
    lat_idx = sapply(Latitude, function(x) which.min(abs(cpc_lat - x))),
    lon_idx = sapply(lon360, function(x) which.min(abs(cpc_lon - x))),
    grid_lat = cpc_lat[lat_idx],
    grid_lon = cpc_lon[lon_idx]
  )

# Build land mask & validate grid cells
# Read one time slice (Jul 13; My birth day) from every year via OPeNDAP.
# A cell is "land" only if it has valid data in ALL years.
cat("Building land mask...\n")
land_mask <- matrix(TRUE, nrow = 720, ncol = 360)  # [lon, lat]

for (y in cpc_years) {
  jul13_idx <- as.integer(as.Date(paste0(y, "-07-13")) - as.Date(paste0(y, "-01-01"))) + 1L
  cat(sprintf("  Checking %d (day %d)\n", y, jul13_idx))
  nc <- nc_open(paste0(opendap_base, "tmax.", y, ".nc"))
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


# Download tmax & tmin via OPeNDAP
unique_cells <- coords %>% distinct(lat_idx, lon_idx)
cat(sprintf("Downloading CPC data for %d unique grid cells across %d years...\n",
            nrow(unique_cells), length(cpc_years)))

# Group cells by latitude for efficient band-wise reading
cells_by_lat <- unique_cells %>%
  group_by(lat_idx) %>%
  summarise(lon_indices = list(lon_idx), .groups = "drop")

cpc_list <- vector("list", length(cpc_years))

for (yi in seq_along(cpc_years)) {
  y <- cpc_years[yi]
  cat(sprintf("[%02d/%d] %d ... ", yi, length(cpc_years), y))

  nc_tmax <- nc_open(paste0(opendap_base, "tmax.", y, ".nc"))
  nc_tmin <- nc_open(paste0(opendap_base, "tmin.", y, ".nc"))
  ndays <- nc_tmax$dim$time$len
  dates <- seq(as.Date(paste0(y, "-01-01")), by = "day", length.out = ndays)

  year_list <- list()

  # Read one latitude band at a time (720 x 1 x ndays, ~1MB per read)
  for (k in 1:nrow(cells_by_lat)) {
    li <- cells_by_lat$lat_idx[k]
    tmax_band <- ncvar_get(nc_tmax, "tmax", start = c(1, li, 1), count = c(720, 1, -1))
    Sys.sleep(1)
    tmin_band <- ncvar_get(nc_tmin, "tmin", start = c(1, li, 1), count = c(720, 1, -1))
    Sys.sleep(1)

    tmax_band[tmax_band < -9.96e+36] <- NA
    tmin_band[tmin_band < -9.96e+36] <- NA

    for (loni in cells_by_lat$lon_indices[[k]]) {
      year_list[[length(year_list) + 1]] <- tibble(
        lat_idx = li,
        lon_idx = loni,
        date = dates,
        tmax = as.numeric(tmax_band[loni, ]),
        tmin = as.numeric(tmin_band[loni, ])
      )
    }
  }

  nc_close(nc_tmax)
  nc_close(nc_tmin)

  cpc_list[[yi]] <- bind_rows(year_list)
  cat("done\n")
}

cpc_data <- bind_rows(cpc_list)

# Remove Feb 29 (leap days)
cpc_data <- cpc_data %>%
  filter(!(month(date) == 2 & day(date) == 29))


# Linear imputation for official missing dates 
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

# 시간, 파일 저장, sink

























