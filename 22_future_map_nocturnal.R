##%######################################################%##
#                                                          #
####               Future map: nocturnal                ####
#                                                          #
##%######################################################%##

# This script projects population trajectories from 2031 to 2050 under four SSP
# scenarios, and a hindcast from 2006 to 2025, using the delta-adjusted climate
# built in script 22. Each of 2000 realisations draws one GCM and one posterior
# draw and applies them to every location, so that populations are classified by
# how often they are projected to grow rather than by a single averaged outcome.
# Using nocturnal-species Bayesian fits (fit_non_N, fit_tropic_N).


# Directories.
inDir_delta <- "10_delta_future_climate/"
inDir_fit   <- "6_bayesian_analyses/"
outDir      <- "22_future_map_nocturnal/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(lubridate)
library(brms)
library(patchwork)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)

sessionInfo()

# Read required data.
deltas       <- read_rds(paste0(inDir_delta, "deltas.rds"))
cpc_data     <- read_rds(paste0(inDir_delta, "cpc_data_ext.rds"))
locs         <- read_rds(paste0(inDir_delta, "locs.rds"))
dropped_locs <- read_rds(paste0(inDir_delta, "dropped_locs.rds"))
fit_non      <- read_rds(paste0(inDir_fit, "fit_non_N.rds"))
fit_tropic   <- read_rds(paste0(inDir_fit, "fit_tropic_N.rds"))

# Locations without future climate data are excluded throughout.
locs <- locs %>% anti_join(dropped_locs, by = "Coordinate")
cat(sprintf("\nProjecting %d locations (%d excluded for missing future climate)\n",
            nrow(locs), nrow(dropped_locs)))

models    <- sort(unique(deltas$model))
scenarios <- sort(unique(deltas$scenario))

base_years  <- sort(unique(deltas$base_year))
year_offset <- 25L

future_transitions <- 2031:2050
past_transitions   <- 2006:2025

# Baseline (1980-2000) annual-mean and monthly SD.
baseline_sd <- cpc_data %>%
  filter(year(date) >= 1980, year(date) <= 2000) %>%
  mutate(year = year(date), month = month(date)) %>%
  group_by(lat_idx, lon_idx, year, month) %>%
  summarise(monthly_tmax = mean(tmax, na.rm = TRUE),
            monthly_tmin = mean(tmin, na.rm = TRUE),
            .groups = "drop") %>%
  group_by(lat_idx, lon_idx) %>%
  summarise(sd_tmax  = sd(monthly_tmax),
            sd_tmin  = sd(monthly_tmin),
            n_months = n(),
            .groups  = "drop")

cat(sprintf("\nMonthly-SD baseline: %d cells, n_months range [%d, %d] (expected 252)\n",
            nrow(baseline_sd), min(baseline_sd$n_months), max(baseline_sd$n_months)))

# Calculate thresholds for extreme events.
# md_seq: MMDD codes for all 365 days of a non-leap year (e.g. 0101..1231).
md_seq <- as.integer(format(seq(as.Date("1994-01-01"),
                                as.Date("1994-12-31"), by = "day"), "%m%d"))
n_md   <- length(md_seq)

# For each calendar day, a centred 15-day window (±7 days),
# wrapping around the year boundary (late Dec <-> early Jan).
md_window <- lapply(seq_len(n_md), function(i) {
  md_seq[((i - 1 + (-7:7)) %% n_md) + 1L]
})

# Per grid cell: 10th/90th percentile of tmax & tmin for each calendar day,
# pooled over the 1980-2000 baseline within that day's 15-day window.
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

# Create function to leave only 3 days or more extreme event.
consec3 <- function(x) {
  x <- ifelse(is.na(x), FALSE, x)
  r <- rle(x); r$values <- r$values & (r$lengths >= 3); inverse.rle(r)
}

# Per-year extreme-event Y/N from one location's daily series with thresholds joined.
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

# Set time frame for given year.
# For year Y: ΔAmax and ΔAmin use (Y, Y-4) while extreme events are based on Y-1.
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

# Observed daily series for the base window, shifted forward 25 years with the
# matching monthly delta added. Day-to-day variability is therefore observed and
# only the monthly level carries the GCM change signal.
cpc_base <- cpc_data %>%
  filter(year(date) >= min(base_years), year(date) <= max(base_years))

build_future_daily <- function(loc, d_loc) {
  cpc_base %>%
    filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx) %>%
    mutate(base_year = year(date), month = month(date), day = day(date)) %>%
    left_join(d_loc, by = c("base_year", "month")) %>%
    transmute(date = make_date(base_year + year_offset, month, day),
              tmax = tmax + d_tmax,
              tmin = tmin + d_tmin)
}

# Predictors for every location under one model x scenario, stacked location-major.
build_predictors_all <- function(model_name, scenario_name, locs_in) {
  d_ms <- deltas %>%
    filter(model == model_name, scenario == scenario_name) %>%
    select(nex_lat_idx, nex_lon_idx, base_year, month, d_tmax, d_tmin)

  map_dfr(seq_len(nrow(locs_in)), function(i) {
    loc <- locs_in[i, ]
    d_loc <- d_ms %>%
      filter(nex_lat_idx == loc$nex_lat_idx, nex_lon_idx == loc$nex_lon_idx) %>%
      select(base_year, month, d_tmax, d_tmin)
    build_predictors_loc(loc, build_future_daily(loc, d_loc), future_transitions) %>%
      mutate(Coordinate_id = loc$Coordinate)
  })
}

# Observed climate, used for the hindcast panel.
build_predictors_past <- function(locs_in) {
  map_dfr(seq_len(nrow(locs_in)), function(i) {
    loc <- locs_in[i, ]
    daily_loc <- cpc_data %>%
      filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx,
             year(date) >= min(past_transitions) - 4L,
             year(date) <= max(past_transitions)) %>%
      select(date, tmax, tmin)
    build_predictors_loc(loc, daily_loc, past_transitions) %>%
      mutate(Coordinate_id = loc$Coordinate)
  })
}

# Summed lambda over the projected transitions, for every posterior draw and
# location. Final size is 100 * 10^(sum of lambda), so a population ends larger
# than it started exactly when this sum is positive.
summed_lambda <- function(pred_all, region) {
  fit <- if (region == "non") fit_non else fit_tropic
  nd  <- pred_all %>%
    mutate(Binomial = "spA", Coordinate = -1L, Time_series_id = -1L)
  pe  <- posterior_epred(fit, newdata = nd,
                         re_formula = NA, allow_new_levels = TRUE)

  ids <- unique(pred_all$Coordinate_id)
  S   <- sapply(ids, function(cid) {
    rowSums(pe[, pred_all$Coordinate_id == cid, drop = FALSE])
  })
  colnames(S) <- as.character(ids)
  S
}

# One summed-lambda matrix per region, assembled back into the order of `locs`.
summed_lambda_all <- function(pred_all) {
  parts <- lapply(c("non", "tropic"), function(rg) {
    ids <- locs$Coordinate[locs$region == rg]
    if (length(ids) == 0) return(NULL)
    summed_lambda(pred_all %>% filter(Coordinate_id %in% ids), rg)
  })
  S <- do.call(cbind, parts)
  S[, as.character(locs$Coordinate), drop = FALSE]
}

# Build predictors and summed lambdas for every model x scenario.
cat("\n=== Building future predictors ===\n")
pred_future <- list()
S_future    <- list()

for (sc in scenarios) {
  for (mo in models) {
    cat(sprintf("  %s %s ...\n", mo, sc))
    p <- build_predictors_all(mo, sc, locs)
    pred_future[[paste(mo, sc)]] <- p
    S_future[[paste(mo, sc)]]    <- summed_lambda_all(p)
  }
}

cat("\n=== Building hindcast predictors ===\n")
pred_past <- build_predictors_past(locs)
S_past    <- summed_lambda_all(pred_past)

n_draws <- nrow(S_past)
cat(sprintf("\nPosterior draws per model: %d\n", n_draws))

# Each realisation takes one GCM and one posterior draw and applies them to every
# location, so that a realisation is one internally consistent world.
n_iter <- 2000
set.seed(1)

realisation_prob <- function(S_list) {
  pick_g <- sample(seq_along(S_list), n_iter, replace = TRUE)
  pick_d <- sample(n_draws,           n_iter, replace = TRUE)
  grew <- vapply(seq_len(n_iter), function(k) {
    S_list[[pick_g[k]]][pick_d[k], ] > 0
  }, logical(nrow(locs)))
  rowMeans(grew)
}

results <- locs %>% select(Coordinate, Latitude, Longitude, region)

for (sc in scenarios) {
  S_list <- S_future[paste(models, sc)]
  results[[paste0("p_", sc)]] <- realisation_prob(S_list)
}
results[["p_current"]] <- realisation_prob(list(S_past))

# Populations are classified by how often they are projected to grow, not by the
# size of the projected change. Bands follow the calibrated likelihood language
# used for climate projections, so that direction and confidence are separated.
classify <- function(p) case_when(
  is.na(p)   ~ NA_character_,
  p >= 0.90  ~ "up_vl",
  p >= 2/3   ~ "up_l",
  p >  1/3   ~ "unclear",
  p >  0.10  ~ "down_l",
  TRUE       ~ "down_vl"
)

status_levels <- c("up_vl", "up_l", "unclear", "down_l", "down_vl")

for (nm in c(paste0("p_", scenarios), "p_current")) {
  results[[sub("^p_", "status_", nm)]] <- classify(results[[nm]])
}

# Tropical populations are reported as a whole, but northern and southern
# non-tropical populations are kept apart because the two hemispheres diverge.
results <- results %>%
  mutate(grp = case_when(region == "tropic" ~ "Tropical",
                         Latitude > 0       ~ "Non-tropical N",
                         TRUE               ~ "Non-tropical S"))

grp_levels   <- c("Non-tropical N", "Non-tropical S", "Tropical")
panel_levels <- c("current", scenarios)

count_tbl <- results %>%
  pivot_longer(starts_with("status_"), names_to = "panel", values_to = "status") %>%
  mutate(grp    = factor(grp, levels = grp_levels),
         panel  = factor(sub("^status_", "", panel), levels = panel_levels),
         status = factor(status, levels = status_levels)) %>%
  count(grp, panel, status, .drop = FALSE) %>%
  pivot_wider(names_from = status, values_from = n, values_fill = 0) %>%
  mutate(n        = down_vl + down_l + unclear + up_l + up_vl,
         increase = up_l + up_vl,
         decrease = down_vl + down_l,
         inc_dec  = if_else(decrease > 0,
                            round(increase / decrease, 2), NA_real_)) %>%
  arrange(grp, panel) %>%
  select(grp, panel, n, down_vl, down_l, unclear, up_l, up_vl, inc_dec)

cat("\n=== Category counts (inc_dec above 1 means increases outnumber decreases) ===\n")
print(as.data.frame(count_tbl), row.names = FALSE)

# Extreme-event rates per GCM, to show how much of the projected change in event
# frequency comes from the choice of GCM rather than from the scenario.
event_cols_non    <- c("SDHW", "SDCS", "SNHW", "SNCS", "WDHW", "WDCS", "WNHW", "WNCS")
event_cols_tropic <- c("DHW", "DCS", "NHW", "NCS")

event_rate <- function(p, cols) {
  cols <- intersect(cols, names(p))
  if (length(cols) == 0) return(tibble(event = character(), rate = double()))
  p %>%
    summarise(across(all_of(cols), ~ mean(.x == "Y", na.rm = TRUE))) %>%
    pivot_longer(everything(), names_to = "event", values_to = "rate")
}

diag_events <- bind_rows(
  map_dfr(names(pred_future), function(k) {
    p <- pred_future[[k]]
    bind_rows(event_rate(p, event_cols_non), event_rate(p, event_cols_tropic)) %>%
      mutate(panel = k)
  }),
  bind_rows(event_rate(pred_past, event_cols_non),
            event_rate(pred_past, event_cols_tropic)) %>%
    mutate(panel = "hindcast")
)

cat("\n=== Extreme-event rates by model x scenario ===\n")
print(as.data.frame(diag_events %>%
                      pivot_wider(names_from = event, values_from = rate) %>%
                      mutate(across(where(is.numeric), ~ round(.x, 3)))),
      row.names = FALSE)

saveRDS(results,     file = paste0(outDir, "future_results_nocturnal.rds"))
saveRDS(diag_events, file = paste0(outDir, "event_rates_nocturnal.rds"))
write_csv(count_tbl, paste0(outDir, "category_counts_nocturnal.csv"))

# Plotting.
# Shape carries the direction and fill carries how confident that direction is.
shape_map <- c(up_vl = 24, up_l = 24, unclear = 21, down_l = 25, down_vl = 25)
fill_map  <- c(up_vl = "#1f4ea1", up_l = "#7fb3e8", unclear = "white",
               down_l = "#f2a0b5", down_vl = "#b00026")
color_map <- c(up_vl = "#1f4ea1", up_l = "#3f7fbf", unclear = "black",
               down_l = "#c9738c", down_vl = "#b00026")

world_sf <- ne_countries(scale = "small", returnclass = "sf")
coast_sf <- ne_coastline(scale = "small", returnclass = "sf")

panel_plot <- function(df, label) {
  df <- df %>% filter(!is.na(status)) %>%
    mutate(status = factor(status, levels = status_levels))
  cnt <- table(factor(df$status, levels = status_levels))
  legend_lab <- setNames(as.character(as.integer(cnt)), status_levels)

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
    scale_shape_manual(name = " ", values = shape_map, labels = legend_lab,
                       drop = FALSE) +
    scale_fill_manual( name = " ", values = fill_map,  labels = legend_lab,
                       drop = FALSE) +
    scale_color_manual(name = " ", values = color_map, labels = legend_lab,
                       drop = FALSE) +
    coord_sf(xlim = c(-180, 180), ylim = c(-60, 85), expand = FALSE) +
    annotate("text", x = -176, y = -55, label = label, hjust = 0, vjust = 0,
             fontface = "bold", size = 4.5) +
    theme_void(base_size = 11) +
    theme(legend.position = "inside",
          legend.position.inside = c(0.05, 0.275),
          legend.justification.inside = c(0, 0),
          legend.title = element_blank(),
          legend.text  = element_text(size = 9),
          legend.key.size = unit(0.4, "cm"),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
          plot.margin  = margin(2, 4, 2, 4))
}

# Key panel, placed beside the hindcast map to explain what the symbols mean.
# Panel legends carry the counts, so only the bands are described here.
key_df <- tibble(
  status = factor(status_levels, levels = status_levels),
  prob   = c("≥ 0.90", "0.66–0.90", "0.33–0.66", "0.10–0.33", "≤ 0.10"),
  label  = c("Very likely increase", "Likely increase",
             "About as likely as not", "Likely decrease", "Very likely decrease"),
  y      = 5:1
)

key_plot <- ggplot(key_df) +
  geom_point(aes(x = 0, y = y, shape = status, fill = status, color = status),
             size = 4.5, stroke = 0.5) +
  geom_text(aes(x = 0.10, y = y, label = prob),  hjust = 0, size = 4.9,
            family = "Arial") +
  geom_text(aes(x = 0.55, y = y, label = label), hjust = 0, size = 4.9,
            family = "Arial", fontface = "bold") +
  scale_shape_manual(values = shape_map, guide = "none") +
  scale_fill_manual( values = fill_map,  guide = "none") +
  scale_color_manual(values = color_map, guide = "none") +
  scale_x_continuous(limits = c(-0.65, 1.85)) +
  scale_y_continuous(limits = c(-0.1, 5.7)) +
  theme_void(base_size = 11, base_family = "Arial") +
  theme(plot.margin = margin(2, 4, 4, 4))

panels <- list()
for (sc in scenarios) {
  d <- results %>%
    transmute(Latitude, Longitude, status = .data[[paste0("status_", sc)]])
  panels[[sc]] <- panel_plot(d, toupper(sc))
}
d_cur <- results %>%
  transmute(Latitude, Longitude, status = status_current)
panels[["current"]] <- panel_plot(d_cur, "2006-2025")

# Layout: hindcast panel top left with the key beside it; SSPs in 2x2 below.
layout <- c(
  patchwork::area(1, 1), patchwork::area(1, 2),
  patchwork::area(2, 1), patchwork::area(2, 2),
  patchwork::area(3, 1), patchwork::area(3, 2)
)
combined <- (panels[["current"]] + theme(plot.margin = margin(2, 4, 4, 4))) +
  key_plot +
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
