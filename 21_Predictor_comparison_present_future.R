##%######################################################%##
#                                                          #
####       Predictor comparison: present vs future      ####
#                                                          #
##%######################################################%##

# This script compute and compare present-day and future predictor values (extreme event rates, ΔAmax, ΔAmin)
# to identify mechanisms driving projected future population change.


# Directories.
inDir_delta  <- "10_delta_future_climate/"
outDir       <- "21_Predictor_comparison_present_future/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(lubridate)

sessionInfo()

# Read required data. Locations, the extended observed series and the monthly
# deltas all come from script 10, so the future series built here are the same
# ones the projections use.
deltas       <- read_rds(paste0(inDir_delta, "deltas.rds"))
cpc_data     <- read_rds(paste0(inDir_delta, "cpc_data_ext.rds"))
locs         <- read_rds(paste0(inDir_delta, "locs.rds"))
dropped_locs <- read_rds(paste0(inDir_delta, "dropped_locs.rds"))

locs        <- locs %>% anti_join(dropped_locs, by = "Coordinate")
locs_non    <- locs %>% filter(region == "non")
locs_tropic <- locs %>% filter(region == "tropic")

base_years  <- sort(unique(deltas$base_year))
year_offset <- 25L

cat(sprintf("\nComparing %d locations (%d excluded for missing future climate)\n",
            nrow(locs), nrow(dropped_locs)))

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

# Daily series for one location. For a scenario, the observed days of the base
# window are shifted forward 25 years and the matching monthly delta is added, so
# present and future differ only by the GCM change signal.
cpc_base <- cpc_data %>%
  filter(year(date) >= min(base_years), year(date) <= max(base_years))

daily_for <- function(loc, model_name, scenario_name) {
  if (scenario_name == "current") {
    cpc_data %>%
      filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx) %>%
      select(date, tmax, tmin)
  } else {
    d_loc <- deltas %>%
      filter(model == model_name, scenario == scenario_name,
             nex_lat_idx == loc$nex_lat_idx, nex_lon_idx == loc$nex_lon_idx) %>%
      select(base_year, month, d_tmax, d_tmin)
    cpc_base %>%
      filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx) %>%
      mutate(base_year = year(date), month = month(date), day = day(date)) %>%
      left_join(d_loc, by = c("base_year", "month")) %>%
      transmute(date = make_date(base_year + year_offset, month, day),
                tmax = tmax + d_tmax,
                tmin = tmin + d_tmin)
  }
}

# Compute present and future predictors
gcms      <- sort(unique(deltas$model))
scenarios <- sort(unique(deltas$scenario))
ev_cols_non    <- c("SDHW", "SDCS", "WDHW", "WDCS", "SNHW", "SNCS", "WNHW", "WNCS", "Amax", "Amin")
ev_cols_tropic <- c("DHW", "DCS", "NHW", "NCS", "Amax", "Amin")

all_res_non    <- list()
all_res_tropic <- list()

for (sc in c("current", scenarios)) {
  cat(sprintf("\nProcessing %s ...\n", sc))

  yrs <- if (sc == "current") 2006:2025 else 2031:2050

  gcm_ids <- if (sc == "current") NA_character_ else gcms

  # Non-tropic: compute event rates per GCM then average
  gcm_mats_non <- lapply(gcm_ids, function(mo) {
    mat <- matrix(NA, nrow = nrow(locs_non), ncol = length(ev_cols_non),
                  dimnames = list(NULL, ev_cols_non))
    for (i in seq_len(nrow(locs_non))) {
      loc    <- locs_non[i, ]
      sd_row <- baseline_sd %>% filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx)
      if (nrow(sd_row) == 0) next
      thr_loc <- thresholds %>%
        filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx) %>%
        select(md, starts_with("thr"))
      daily <- daily_for(loc, mo, sc)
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
  gcm_mats_tropic <- lapply(gcm_ids, function(mo) {
    mat <- matrix(NA, nrow = nrow(locs_tropic), ncol = length(ev_cols_tropic),
                  dimnames = list(NULL, ev_cols_tropic))
    for (i in seq_len(nrow(locs_tropic))) {
      loc    <- locs_tropic[i, ]
      sd_row <- baseline_sd %>% filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx)
      if (nrow(sd_row) == 0) next
      thr_loc <- thresholds %>%
        filter(lat_idx == loc$lat_idx, lon_idx == loc$lon_idx) %>%
        select(md, starts_with("thr"))
      daily <- daily_for(loc, mo, sc)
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

# Non-tropical rows are split by hemisphere; row order matches locs_non.
idx_N <- which(locs_non$Latitude > 0)
idx_S <- which(locs_non$Latitude < 0)

cat(sprintf("\nNon-tropic locations: %d north, %d south | Tropic: %d\n",
            length(idx_N), length(idx_S), nrow(locs_tropic)))

subset_rows <- function(all_res, idx) lapply(all_res, function(m) m[idx, , drop = FALSE])

result_non    <- summarise_res(all_res_non,                     ev_cols_non,    scenarios)
result_non_N  <- summarise_res(subset_rows(all_res_non, idx_N), ev_cols_non,    scenarios)
result_non_S  <- summarise_res(subset_rows(all_res_non, idx_S), ev_cols_non,    scenarios)
result_tropic <- summarise_res(all_res_tropic,                  ev_cols_tropic, scenarios)

report_res <- function(res, ev_cols, label) {
  cat(sprintf("\n\n=== %s: mean predictor values (present / future) ===\n", label))
  print(res, n = Inf)

  cat(sprintf("\n=== %s: change (future - current) ===\n", label))
  cur <- res %>% filter(scenario == "current") %>%
    select(all_of(ev_cols)) %>% unlist()
  res %>%
    filter(scenario != "current") %>%
    mutate(across(all_of(ev_cols), ~ round(.x - cur[[cur_column()]], 3))) %>%
    print(n = Inf)
}

report_res(result_non,    ev_cols_non,    "Non-tropic (all)")
report_res(result_non_N,  ev_cols_non,    "Non-tropic (north)")
report_res(result_non_S,  ev_cols_non,    "Non-tropic (south)")
report_res(result_tropic, ev_cols_tropic, "Tropic")

# Save prepared data & clean up.
write_csv(result_non,    paste0(outDir, "predictor_comparison_non.csv"))
write_csv(result_non_N,  paste0(outDir, "predictor_comparison_non_north.csv"))
write_csv(result_non_S,  paste0(outDir, "predictor_comparison_non_south.csv"))
write_csv(result_tropic, paste0(outDir, "predictor_comparison_tropic.csv"))

t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
