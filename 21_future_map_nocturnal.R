##%######################################################%##
#                                                          #
####            Future map: Nocturnal species           ####
#                                                          #
##%######################################################%##

# This script projects population trajectories from 2030 to 2050 under four
# SSP scenarios and one current trajectory from 2006 to 2025 (CPC).
# Using nocturnal-species Bayesian fits (fit_non_N, fit_tropic_N).


# Directories.
dataDir       <- "0_data/"
inDir_loc     <- "5_extract_species_diel_pattern/"
inDir_cpc     <- "2_calculate_amax_amin/"
inDir_fit     <- "6_bayesian_analyses/"
nex_cache_dir <- "10_future_map/"
outDir        <- "21_future_map_nocturnal/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(ncdf4)
library(brms)
library(patchwork)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)

sessionInfo()

# Read required data.
LPD_biotime_non    <- read_rds(paste0(inDir_loc, "LPD_biotime_non.rds"))
LPD_biotime_tropic <- read_rds(paste0(inDir_loc, "LPD_biotime_tropic.rds"))
coords             <- read_rds(paste0(inDir_cpc, "coords.rds"))
cpc_data           <- read_rds(paste0(inDir_cpc, "cpc_data.rds"))
fit_non            <- read_rds(paste0(inDir_fit, "fit_non_N.rds"))
fit_tropic         <- read_rds(paste0(inDir_fit, "fit_tropic_N.rds"))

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

# Aaa CPC 2022-2025 to cpc_data.
cpc_extra_years  <- 2022:2025
unique_cpc_cells <- locs %>% distinct(lat_idx, lon_idx)
tmax_dir         <- paste0(dataDir, "tmax/")
tmin_dir         <- paste0(dataDir, "tmin/")
cpc_extra_list   <- vector("list", length(cpc_extra_years))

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
}

cpc_data <- bind_rows(cpc_data, bind_rows(cpc_extra_list)) %>%
  filter(!(month(date) == 2 & day(date) == 29)) %>%
  arrange(lat_idx, lon_idx, date)

rm(cpc_extra_list)


# Baseline (1980-2000) annual-mean and monthly SD per CPC cell.
baseline_sd <- cpc_data %>%
  filter(year(date) >= 1980, year(date) <= 2000) %>%
  mutate(year = year(date), month = month(date)) %>%
  group_by(lat_idx, lon_idx, year, month) %>%
  summarise(monthly_tmax = mean(tmax),
            monthly_tmin = mean(tmin),
            .groups = "drop") %>%
  group_by(lat_idx, lon_idx) %>%
  summarise(sd_tmax  = sd(monthly_tmax),
            sd_tmin  = sd(monthly_tmin),
            n_months = n(),
            .groups  = "drop")

cat(sprintf("\nMonthly-SD baseline: %d cells, n_months range [%d, %d] (expected 252)\n",
            nrow(baseline_sd), min(baseline_sd$n_months), max(baseline_sd$n_months)))

# Per-cell calendar-day thresholds (10/90 percentile, centred 15-day window).
md_seq    <- as.integer(format(seq(as.Date("1994-01-01"),
                                   as.Date("1994-12-31"), by = "day"),
                               "%m%d"))
n_md      <- length(md_seq)
md_window <- lapply(seq_len(n_md), function(i) {
  md_seq[((i - 1 + (-7:7)) %% n_md) + 1L]
})

compute_thresholds <- function(cell_df) {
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
  tibble(md = md_seq,
         thr_tmax_hw = thr_tmax_hw, thr_tmax_cs = thr_tmax_cs,
         thr_tmin_hw = thr_tmin_hw, thr_tmin_cs = thr_tmin_cs)
}

cat("Computing per-cell calendar-day thresholds ...\n")
thresholds <- cpc_data %>%
  group_by(lat_idx, lon_idx) %>%
  group_modify(~ compute_thresholds(.x)) %>%
  ungroup()

# Create function that leave only 3 days or more extreme events.
consec3 <- function(x) {
  x <- ifelse(is.na(x), FALSE, x)
  r <- rle(x); r$values <- r$values & (r$lengths >= 3); inverse.rle(r)
}

events_non_year <- function(df, grid_lat) {
  df %>%
    arrange(date) %>%
    mutate(tmax_hw_e = consec3(tmax >= thr_tmax_hw),
           tmax_cs_e = consec3(tmax <= thr_tmax_cs),
           tmin_hw_e = consec3(tmin >= thr_tmin_hw),
           tmin_cs_e = consec3(tmin <= thr_tmin_cs),
           yr        = year(date),
           season    = case_when(
             grid_lat > 0 & month(date) %in% c(6, 7, 8)  ~ "S",
             grid_lat > 0 & month(date) %in% c(12, 1, 2) ~ "W",
             grid_lat < 0 & month(date) %in% c(12, 1, 2) ~ "S",
             grid_lat < 0 & month(date) %in% c(6, 7, 8)  ~ "W",
             TRUE ~ NA_character_)) %>%
    filter(!is.na(season)) %>%
    group_by(yr, season) %>%
    summarise(d_hw = any(tmax_hw_e), d_cs = any(tmax_cs_e),
              n_hw = any(tmin_hw_e), n_cs = any(tmin_cs_e),
              .groups = "drop") %>%
    pivot_wider(names_from = season,
                values_from = c(d_hw, d_cs, n_hw, n_cs),
                names_glue  = "{season}{.value}") %>%
    mutate(across(-yr, ~ if_else(.x, "Y", "N"))) %>%
    rename(SDHW = Sd_hw, SDCS = Sd_cs, SNHW = Sn_hw, SNCS = Sn_cs,
           WDHW = Wd_hw, WDCS = Wd_cs, WNHW = Wn_hw, WNCS = Wn_cs)
}

events_tropic_year <- function(df) {
  df %>%
    arrange(date) %>%
    mutate(tmax_hw_e = consec3(tmax >= thr_tmax_hw),
           tmax_cs_e = consec3(tmax <= thr_tmax_cs),
           tmin_hw_e = consec3(tmin >= thr_tmin_hw),
           tmin_cs_e = consec3(tmin <= thr_tmin_cs),
           yr        = year(date)) %>%
    group_by(yr) %>%
    summarise(DHW = if_else(any(tmax_hw_e), "Y", "N"),
              DCS = if_else(any(tmax_cs_e), "Y", "N"),
              NHW = if_else(any(tmin_hw_e), "Y", "N"),
              NCS = if_else(any(tmin_cs_e), "Y", "N"),
              .groups = "drop")
}


nex_models <- tibble(
  model       = c("GFDL-ESM4", "MRI-ESM2-0", "UKESM1-0-LL"),
  realization = c("r1i1p1f1",  "r1i1p1f1",   "r1i1p1f2"),
  grid        = c("gr1",       "gn",         "gn")
)
scenarios <- c("ssp126", "ssp245", "ssp370", "ssp585")

classify <- function(N) case_when(
  is.na(N) ~ NA_character_,
  N >= 105  ~ "up",
  N <= 95   ~ "down",
  TRUE      ~ "stable"
)

# Per-location predictor table for given transition years.
build_predictors_loc <- function(loc, daily_loc, transitions) {
  ann <- daily_loc %>%
    mutate(year = year(date)) %>%
    group_by(year) %>%
    summarise(mean_tmax = mean(tmax, na.rm = TRUE),
              mean_tmin = mean(tmin, na.rm = TRUE),
              .groups = "drop")

  thr_loc <- thresholds %>%
    filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx) %>%
    select(md, thr_tmax_hw, thr_tmax_cs, thr_tmin_hw, thr_tmin_cs)

  daily_thr <- daily_loc %>%
    mutate(md = month(date) * 100L + day(date)) %>%
    left_join(thr_loc, by = "md")

  ev <- if (loc$region == "non") {
    events_non_year(daily_thr, loc$grid_lat)
  } else {
    events_tropic_year(daily_thr)
  }

  sd_row <- baseline_sd %>%
    filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx)

  tibble(year = transitions) %>%
    left_join(ann, by = "year") %>%
    rename(mean_tmax_now = mean_tmax, mean_tmin_now = mean_tmin) %>%
    mutate(year_prev = year - 4L) %>%
    left_join(ann, by = c("year_prev" = "year")) %>%
    rename(mean_tmax_prev = mean_tmax, mean_tmin_prev = mean_tmin) %>%
    mutate(
      `ΔAmax`    = (mean_tmax_now - mean_tmax_prev) / sd_row$sd_tmax / 4,
      `ΔAmin`    = (mean_tmin_now - mean_tmin_prev) / sd_row$sd_tmin / 4,
      event_year = year - 1L
    ) %>%
    left_join(ev, by = c("event_year" = "yr")) %>%
    select(-mean_tmax_now, -mean_tmin_now, -mean_tmax_prev, -mean_tmin_prev,
           -year_prev, -event_year)
}

# Calculate posterior lambda for each population. No random effects involved.
predict_lambda <- function(predictors_df, region) {
  fit <- if (region == "non") fit_non else fit_tropic
  nd  <- predictors_df %>%
    mutate(Binomial = "spA", Coordinate = -1L, Time_series_id = -1L)
  pe  <- posterior_epred(fit, newdata = nd,
                         re_formula = NA, allow_new_levels = TRUE)
  colMeans(pe)
}

evolve_population <- function(predictors_df, region, start_size = 100) {
  lam <- predict_lambda(predictors_df, region)
  if (anyNA(lam)) return(NA_real_)
  start_size * prod(10 ^ lam)
}

# Run pipeline for a daily climate object in every location.
run_pipeline <- function(daily, locs_in, transitions,
                         cell_lat_col, cell_lon_col) {
  land_cells <- daily %>%
    group_by(.data[[cell_lat_col]], .data[[cell_lon_col]]) %>%
    summarise(has_data = !all(is.na(tmax)), .groups = "drop") %>%
    filter(has_data)

  out <- numeric(nrow(locs_in))
  for (i in seq_len(nrow(locs_in))) {
    loc <- locs_in[i, ]
    daily_loc <- daily %>%
      filter(.data[[cell_lat_col]] == loc[[cell_lat_col]],
             .data[[cell_lon_col]] == loc[[cell_lon_col]])
    if (nrow(daily_loc) == 0 || all(is.na(daily_loc$tmax))) {
      lat_i <- loc[[cell_lat_col]]
      lon_i <- loc[[cell_lon_col]]
      adj <- tibble(
        "{cell_lat_col}" := lat_i + c(-1L,  1L,  0L,  0L),
        "{cell_lon_col}" := lon_i + c( 0L,  0L, -1L,  1L)
      ) %>%
        inner_join(land_cells, by = c(cell_lat_col, cell_lon_col))
      nearest <- adj %>%
        mutate(dist = sqrt((.data[[cell_lat_col]] - lat_i)^2 +
                           (.data[[cell_lon_col]] - lon_i)^2)) %>%
        arrange(dist) %>% slice(1)
      if (nrow(nearest) == 0) { out[i] <- NA_real_; next }
      daily_loc <- daily %>%
        filter(.data[[cell_lat_col]] == nearest[[cell_lat_col]],
               .data[[cell_lon_col]] == nearest[[cell_lon_col]])
    }
    pred <- build_predictors_loc(loc, daily_loc, transitions)
    if (anyNA(pred[, c("ΔAmax", "ΔAmin")])) {
      out[i] <- NA_real_
    } else {
      out[i] <- evolve_population(pred, loc$region)
    }
  }
  out
}

# Future projections: 2031-2050.
# Per-GCM pipeline independently; average final N across GCMs, then classify.
future_transitions <- 2031:2050
future_results     <- locs %>% select(Coordinate, Latitude, Longitude, region)

for (sc in scenarios) {
  gcm_N <- lapply(seq_len(nrow(nex_models)), function(mi) {
    daily <- read_rds(paste0(nex_cache_dir, "ms_",
                             nex_models$model[mi], "_", sc, ".rds"))
    run_pipeline(daily, locs, future_transitions, "nex_lat_idx", "nex_lon_idx")
  })
  N_mean <- rowMeans(do.call(cbind, gcm_N), na.rm = TRUE)
  N_mean[is.nan(N_mean)] <- NA_real_
  future_results[[paste0("status_", sc)]] <- classify(N_mean)
}

# Current map: 2006-2025 using CPC.
cpc_recent <- cpc_data %>% filter(year(date) >= 2002, year(date) <= 2025)
N_cur <- run_pipeline(cpc_recent, locs, transitions = 2006:2025,
                      "lat_idx", "lon_idx")
future_results[["status_current"]] <- classify(N_cur)

saveRDS(future_results, file = paste0(outDir, "future_results_nocturnal.rds"))

# Plotting.
shape_map <- c(up = 24, down = 25, stable = 21)
fill_map  <- c(up = "#1f4ea1", down = "#b00026", stable = "white")
color_map <- c(up = "#1f4ea1", down = "#b00026", stable = "black")

world_sf <- ne_countries(scale = "small", returnclass = "sf")
coast_sf <- ne_coastline(scale = "small", returnclass = "sf")

panel_plot <- function(df, label) {
  df <- df %>% filter(!is.na(status)) %>%
    mutate(status = factor(status, levels = c("up", "down", "stable")))
  cnt <- table(df$status)
  legend_lab <- c(
    up     = as.character(cnt[["up"]]),
    down   = as.character(cnt[["down"]]),
    stable = as.character(cnt[["stable"]])
  )

  ggplot() +
    geom_sf(data = world_sf, fill = "grey85", color = NA) +
    geom_sf(data = coast_sf, color = "grey50", linewidth = 0.15) +
    annotate("segment", x = -180, xend = 180, y =  23.5, yend =  23.5,
             linetype = "dashed", color = "grey40", linewidth = 0.3) +
    annotate("segment", x = -180, xend = 180, y = -23.5, yend = -23.5,
             linetype = "dashed", color = "grey40", linewidth = 0.3) +
    geom_point(data = df, aes(x = Longitude, y = Latitude,
                              shape = status, fill = status, color = status),
               size = 2.6, stroke = 0.4) +
    scale_shape_manual(name = " ", values = shape_map, labels = legend_lab) +
    scale_fill_manual( name = " ", values = fill_map,  labels = legend_lab) +
    scale_color_manual(name = " ", values = color_map, labels = legend_lab) +
    coord_sf(xlim = c(-180, 180), ylim = c(-60, 85), expand = FALSE) +
    annotate("text", x = -176, y = -55, label = label, hjust = 0, vjust = 0,
             fontface = "bold", size = 4.5) +
    theme_void(base_size = 11) +
    theme(legend.position = "inside",
          legend.position.inside = c(0.05, 0.30),
          legend.justification.inside = c(0, 0),
          legend.title = element_blank(),
          legend.text  = element_text(size = 9),
          legend.key.size = unit(0.4, "cm"),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
          plot.margin  = margin(2, 4, 2, 4))
}

panels <- list()
for (sc in scenarios) {
  d <- future_results %>%
    transmute(Latitude, Longitude, status = .data[[paste0("status_", sc)]])
  panels[[sc]] <- panel_plot(d, toupper(sc))
}
d_cur <- future_results %>%
  transmute(Latitude, Longitude, status = status_current)
panels[["current"]] <- panel_plot(d_cur, "2006-2025")

layout <- c(
  patchwork::area(1, 1, 1, 2),
  patchwork::area(2, 1), patchwork::area(2, 2),
  patchwork::area(3, 1), patchwork::area(3, 2)
)
combined <- (panels[["current"]] + theme(plot.margin = margin(2, 4, 4, 4))) +
  panels[["ssp126"]] + panels[["ssp245"]] +
  panels[["ssp370"]] + panels[["ssp585"]] +
  plot_layout(design = layout, heights = c(1, 1, 1))

# Save prepared data & clean up.
ggsave(paste0(outDir, "future_map_nocturnal.png"),
       combined, width = 14, height = 9, dpi = 300, bg = "white")

t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
