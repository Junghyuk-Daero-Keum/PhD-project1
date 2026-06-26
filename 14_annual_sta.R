##%######################################################%##
#                                                          #
####  Supplementary: Bayesian analyses with annual SD   ####
#                                                          #
##%######################################################%##

# Sensitivity analysis: refit the main Bayesian models using the SD of
# 21 annual means (1980-2000) per grid cell as the denominator for
# ΔAmax/ΔAmin, instead of the SD of 252 monthly means used in the main
# (monthly-SD) pipeline. All other model structure, data, random effects,
# and extreme-event variables are identical.
#
# Reads the monthly-SD pipeline outputs, recomputes ΔAmax/ΔAmin with the
# annual-SD denominator, fits the six Bayesian hierarchical models, and
# produces a forest plot of fixed effects.

# Directories.
inDir_loc <- "5_extract_species_diel_pattern/"
inDir_cpc <- "2_calculate_amax_amin/"
outDir    <- "14_annual_sta/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

library(tidyverse)
library(brms)
library(patchwork)

sessionInfo()


# Read upstream data from the monthly-SD pipeline.
LPD_biotime_non    <- read_rds(paste0(inDir_loc, "LPD_biotime_non.rds"))
LPD_biotime_tropic <- read_rds(paste0(inDir_loc, "LPD_biotime_tropic.rds"))
coords             <- read_rds(paste0(inDir_cpc, "coords.rds"))
cpc_data           <- read_rds(paste0(inDir_cpc, "cpc_data.rds"))


# Drop monthly-SD ΔAmax/ΔAmin so we can attach annual-SD versions.
LPD_biotime_non    <- LPD_biotime_non    %>% select(-any_of(c("ΔAmax", "ΔAmin")))
LPD_biotime_tropic <- LPD_biotime_tropic %>% select(-any_of(c("ΔAmax", "ΔAmin")))


# Annual mean tmax/tmin per grid cell (numerator inputs).
annual_means <- cpc_data %>%
  mutate(year = year(date)) %>%
  group_by(lat_idx, lon_idx, year) %>%
  summarise(
    mean_tmax = mean(tmax, na.rm = TRUE),
    mean_tmin = mean(tmin, na.rm = TRUE),
    .groups = "drop"
  )

# Baseline 1980-2000: SD of 21 annual means per cell (annual-SD denominator).
baseline_annual <- annual_means %>%
  filter(year >= 1980, year <= 2000) %>%
  group_by(lat_idx, lon_idx) %>%
  summarise(
    baseline_sd_tmax = sd(mean_tmax),
    baseline_sd_tmin = sd(mean_tmin),
    n_years          = n(),
    .groups = "drop"
  )

cat(sprintf("\nAnnual-SD baseline: %d cells, n_years range [%d, %d] (expected 21)\n",
            nrow(baseline_annual),
            min(baseline_annual$n_years), max(baseline_annual$n_years)))


# Function to attach annual-SD ΔAmax/ΔAmin via Coordinate -> (lat_idx, lon_idx).
attach_annual_DA <- function(df) {
  df %>%
    left_join(coords %>% select(Coordinate, lat_idx, lon_idx), by = "Coordinate") %>%
    left_join(annual_means, by = c("lat_idx", "lon_idx", "Year" = "year")) %>%
    rename(mean_tmax_now = mean_tmax, mean_tmin_now = mean_tmin) %>%
    mutate(year_minus4 = Year - 4L) %>%
    left_join(annual_means, by = c("lat_idx", "lon_idx", "year_minus4" = "year")) %>%
    rename(mean_tmax_prev = mean_tmax, mean_tmin_prev = mean_tmin) %>%
    left_join(baseline_annual %>% select(lat_idx, lon_idx, baseline_sd_tmax, baseline_sd_tmin),
              by = c("lat_idx", "lon_idx")) %>%
    mutate(
      `ΔAmax` = (mean_tmax_now - mean_tmax_prev) / baseline_sd_tmax / 4,
      `ΔAmin` = (mean_tmin_now - mean_tmin_prev) / baseline_sd_tmin / 4
    ) %>%
    select(-mean_tmax_now, -mean_tmin_now, -mean_tmax_prev, -mean_tmin_prev,
           -baseline_sd_tmax, -baseline_sd_tmin, -lat_idx, -lon_idx, -year_minus4) %>%
    filter(!is.na(`ΔAmax`), !is.na(`ΔAmin`))
}

LPD_biotime_non    <- attach_annual_DA(LPD_biotime_non)
LPD_biotime_tropic <- attach_annual_DA(LPD_biotime_tropic)


# Subset by diel pattern.
LPD_biotime_non_D    <- LPD_biotime_non    %>% filter(Activity_time == "Diurnal")
LPD_biotime_non_N    <- LPD_biotime_non    %>% filter(Activity_time == "Nocturnal")
LPD_biotime_tropic_D <- LPD_biotime_tropic %>% filter(Activity_time == "Diurnal")
LPD_biotime_tropic_N <- LPD_biotime_tropic %>% filter(Activity_time == "Nocturnal")


# Model formulas (identical to main monthly-SD pipeline).
formula_non <- Lambda ~ `ΔAmax` + `ΔAmin` +
  SDHW + SDCS + WDHW + WDCS + SNHW + SNCS + WNHW + WNCS +
  (1 | Binomial) + (1 | Coordinate) + (1 | Time_series_id)

formula_tropic <- Lambda ~ `ΔAmax` + `ΔAmin` +
  DHW + DCS + NHW + NCS +
  (1 | Binomial) + (1 | Coordinate) + (1 | Time_series_id)


# Fit Bayesian hierarchical models.
n_cores <- parallel::detectCores()

fit_non      <- brm(formula_non,    data = LPD_biotime_non,      cores = n_cores)
fit_non_D    <- brm(formula_non,    data = LPD_biotime_non_D,    cores = n_cores)
fit_non_N    <- brm(formula_non,    data = LPD_biotime_non_N,    cores = n_cores)

fit_tropic   <- brm(formula_tropic, data = LPD_biotime_tropic,   cores = n_cores)
fit_tropic_D <- brm(formula_tropic, data = LPD_biotime_tropic_D, cores = n_cores)
fit_tropic_N <- brm(formula_tropic, data = LPD_biotime_tropic_N, cores = n_cores)


cat("\n=== brms: non-tropic (all)       ===\n"); print(summary(fit_non))
cat("\n=== brms: non-tropic (Diurnal)   ===\n"); print(summary(fit_non_D))
cat("\n=== brms: non-tropic (Nocturnal) ===\n"); print(summary(fit_non_N))
cat("\n=== brms: tropic     (all)       ===\n"); print(summary(fit_tropic))
cat("\n=== brms: tropic     (Diurnal)   ===\n"); print(summary(fit_tropic_D))
cat("\n=== brms: tropic     (Nocturnal) ===\n"); print(summary(fit_tropic_N))


# Save fits.
saveRDS(fit_non,      file = paste0(outDir, "fit_non.rds"))
saveRDS(fit_non_D,    file = paste0(outDir, "fit_non_D.rds"))
saveRDS(fit_non_N,    file = paste0(outDir, "fit_non_N.rds"))
saveRDS(fit_tropic,   file = paste0(outDir, "fit_tropic.rds"))
saveRDS(fit_tropic_D, file = paste0(outDir, "fit_tropic_D.rds"))
saveRDS(fit_tropic_N, file = paste0(outDir, "fit_tropic_N.rds"))


# Forest plot.
var_order <- c("ΔAmax", "ΔAmin",
               "SDHW", "SDCS", "WDHW", "WDCS",
               "SNHW", "SNCS", "WNHW", "WNCS",
               "DHW", "DCS", "NHW", "NCS")

extract_fx <- function(fit, label) {
  fx <- fixef(fit, probs = c(0.025, 0.165, 0.835, 0.975))
  fx <- fx[rownames(fx) != "Intercept", , drop = FALSE]
  nm <- rownames(fx)
  nm <- ifelse(nm %in% c("ΔAmax", "ΔAmin"), nm, sub("Y$", "", nm))
  tibble(
    model = label,
    var   = nm,
    est   = fx[, "Estimate"],
    lo95  = fx[, "Q2.5"],
    lo67  = fx[, "Q16.5"],
    hi67  = fx[, "Q83.5"],
    hi95  = fx[, "Q97.5"]
  )
}

forest_non <- bind_rows(
  extract_fx(fit_non,   "All"),
  extract_fx(fit_non_D, "Diurnal"),
  extract_fx(fit_non_N, "Nocturnal")
)

forest_tropic <- bind_rows(
  extract_fx(fit_tropic,   "All"),
  extract_fx(fit_tropic_D, "Diurnal"),
  extract_fx(fit_tropic_N, "Nocturnal")
)

continuous_vars <- c("ΔAmax", "ΔAmin")

plot_forest_sub <- function(df, vars_subset,
                            x_label = NULL, show_strip = TRUE) {
  df_sub <- df %>% filter(var %in% vars_subset)
  vars   <- intersect(var_order, df_sub$var)

  abs_max <- max(abs(c(df_sub$lo95, df_sub$hi95)), na.rm = TRUE)
  xlim    <- c(-1, 1) * abs_max * 1.05

  df_sub <- df_sub %>% mutate(
    var   = factor(var,   levels = rev(vars)),
    model = factor(model, levels = c("All", "Diurnal", "Nocturnal"))
  )

  ggplot(df_sub, aes(x = est, y = var)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_linerange(aes(xmin = lo95, xmax = hi95),
                   color = "firebrick", linewidth = 0.4) +
    geom_linerange(aes(xmin = lo67, xmax = hi67),
                   color = "firebrick", linewidth = 1.4) +
    geom_point(color = "firebrick", size = 2) +
    facet_wrap(~ model, nrow = 1) +
    scale_x_continuous(
      limits = xlim,
      breaks = function(lim) {
        b <- scales::extended_breaks()(lim)
        if (length(b) > 2) b[-c(1, length(b))] else b
      }) +
    labs(x = x_label, y = NULL) +
    theme_classic() +
    theme(strip.text       = if (show_strip)
                               element_text(face = "bold", size = 11)
                             else element_blank(),
          strip.background = element_blank(),
          axis.title.x     = element_text(face = "bold", size = 12,
                                          margin = margin(t = 8)),
          axis.text.y      = element_text(size = 10, face = "bold"))
}

plot_forest_region <- function(df) {
  bin_vars <- setdiff(intersect(var_order, unique(df$var)), continuous_vars)
  p_cont <- plot_forest_sub(df, continuous_vars,
                            x_label = NULL, show_strip = TRUE)
  p_bin  <- plot_forest_sub(df, bin_vars,
                            x_label = "Posterior coefficient (λ)",
                            show_strip = FALSE)
  list(cont = p_cont, bin = p_bin,
       n_cont = length(continuous_vars), n_bin = length(bin_vars))
}

title_block <- function(label) {
  ggplot(tibble(x = 0, y = 0.5, label = label),
         aes(x, y, label = label)) +
    geom_label(hjust = 0, vjust = 0.5,
               fill = NA, color = "black",
               label.padding = unit(0.35, "lines"),
               label.r = unit(0, "lines"),
               fontface = "bold", size = 4.7) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(2, 2, 2, 2))
}

parts_non    <- plot_forest_region(forest_non)
parts_tropic <- plot_forest_region(forest_tropic)

combined <- title_block("Non-tropic") /
              parts_non$cont / parts_non$bin /
            title_block("Tropic") /
              parts_tropic$cont / parts_tropic$bin +
  plot_layout(heights = c(0.8,
                          parts_non$n_cont   + 0.8, parts_non$n_bin,
                          0.8,
                          parts_tropic$n_cont + 0.8, parts_tropic$n_bin))

ggsave(paste0(outDir, "bayesian_forest_annual_sta.png"),
       combined, width = 11, height = 10, dpi = 300, bg = "white")


t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
