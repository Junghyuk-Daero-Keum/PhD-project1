##%######################################################%##
#                                                          #
####      Richness-weighted projection summary          ####
#                                                          #
##%######################################################%##

# This script re-summarises the projected probabilities of population increase from script 11,
# weighting locations so that their latitudinal distribution matches the latitudinal distribution
# of reptile species richness.


# Directories.
dataDir <- "0_data/"
inDir   <- "11_future_map/"
outDir  <- "24_richness_weighted_projection/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(sf)
library(fasterize)
library(terra)

sessionInfo()

# Read required data. 
future_results <- read_rds(paste0(inDir, "future_results.rds"))

gard <- st_read(paste0(dataDir, "Gard_1_7_ranges.shp"), quiet = TRUE)
gard$one <- 1L

r_template <- raster::raster(raster::extent(-180, 180, -90, 90),
                             resolution = 0.5,
                             crs = "+proj=longlat +datum=WGS84")

richness <- rast(fasterize(gard, r_template, field = "one", fun = "sum"))
names(richness) <- "richness"

rich_df <- as.data.frame(richness, xy = TRUE, na.rm = TRUE)

# Weights based on each 5-degree latitude band 
band_width  <- 5
band_breaks <- sort(unique(c(seq(-90, 90, band_width), -23.5, 23.5)))

bands <- rich_df %>%
  mutate(band = cut(y, band_breaks, right = FALSE)) %>%
  group_by(band) %>%
  summarise(richness = sum(richness), .groups = "drop") %>%
  mutate(share = richness / sum(richness))

locs <- future_results %>%
  mutate(band = cut(Latitude, band_breaks, right = FALSE))

n_band <- count(locs, band, name = "n_loc")

weighted_locs <- locs %>%
  left_join(bands,  by = "band") %>%
  left_join(n_band, by = "band") %>%
  mutate(w = share / n_loc)

# Weighted summary, laid out as in Table 2.
grp_levels   <- c("Global", "Non-tropical (North)", "Non-tropical (South)", "Tropical")
panel_labels <- c(current = "Hindcast",  ssp126 = "SSP1-2.6", ssp245 = "SSP2-4.5",
                  ssp370  = "SSP3-7.0",  ssp585 = "SSP5-8.5")

p_long <- weighted_locs %>%
  mutate(grp = recode(grp, "Non-tropical N" = "Non-tropical (North)",
                           "Non-tropical S" = "Non-tropical (South)")) %>%
  select(grp, w, starts_with("p_")) %>%
  pivot_longer(starts_with("p_"), names_to = "panel", values_to = "p") %>%
  mutate(panel = sub("^p_", "", panel))

prob_weighted <- bind_rows(p_long, p_long %>% mutate(grp = "Global")) %>%
  group_by(grp, panel) %>%
  summarise(p = weighted.mean(p, w), .groups = "drop") %>%
  mutate(Region = factor(grp,   levels = grp_levels),
         panel  = factor(panel, levels = names(panel_labels), labels = panel_labels),
         p      = round(p, 3)) %>%
  arrange(Region, panel) %>%
  select(Region, panel, p) %>%
  pivot_wider(names_from = panel, values_from = p)

cat("\n=== Mean probability of increase, richness-weighted ===\n")
print(as.data.frame(prob_weighted), row.names = FALSE)

# Save prepared data & clean up.
write_csv(prob_weighted, paste0(outDir, "mean_probability_weighted.csv"))

t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
