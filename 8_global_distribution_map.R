##%######################################################%##
#                                                          #
####              Global distribution map               ####
#                                                          #
##%######################################################%##

# This script projects locations of reptile populations against global species distribution.

# Directories.
dataDir <- "0_data/"
inDir  <- "5_extract_species_diel_pattern/"
outDir  <- "8_global_distribution_map/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(sf)
library(fasterize)
library(terra)
library(patchwork)

sessionInfo()


# Read required data.
LPD_biotime_non    <- read_rds(paste0(inDir, "LPD_biotime_non.rds"))
LPD_biotime_tropic <- read_rds(paste0(inDir, "LPD_biotime_tropic.rds"))

locs <- bind_rows(LPD_biotime_non, LPD_biotime_tropic) %>%
  distinct(Coordinate, Latitude, Longitude)


# Build species richness raster from GARD range polygons.
# 1-degree global grid; each cell counts overlapping species ranges.
cat("Loading GARD polygons...\n")
gard <- st_read(paste0(dataDir, "Gard_1_7_ranges.shp"), quiet = TRUE)
gard$one <- 1L
cat(sprintf("  %d range polygons loaded\n", nrow(gard)))

r_template <- raster::raster(raster::extent(-180, 180, -90, 90),
                             resolution = 1,
                             crs = "+proj=longlat +datum=WGS84")

cat("Rasterizing richness...\n")
richness_r <- fasterize(gard, r_template, field = "one", fun = "sum")
richness <- rast(richness_r)
names(richness) <- "richness"

writeRaster(richness, paste0(outDir, "richness.tif"), overwrite = TRUE)

rich_df <- as.data.frame(richness, xy = TRUE, na.rm = TRUE)


# Main map: richness raster + world outline + dataset points + tropic lines.
world <- map_data("world")

map_plot <- ggplot() +
  geom_raster(data = rich_df, aes(x = x, y = y, fill = richness)) +
  geom_polygon(data = world, aes(x = long, y = lat, group = group),
               fill = NA, color = "grey30", linewidth = 0.15) +
  geom_hline(yintercept = c(23.5, -23.5),
             linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_point(data = locs, aes(x = Longitude, y = Latitude),
             shape = 21, fill = "green3", color = "black",
             size = 1.3, stroke = 0.25) +
  scale_fill_viridis_c(option = "plasma", name = "Species richness",
                       na.value = "transparent") +
  coord_fixed(xlim = c(-180, 180), ylim = c(-60, 85), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_void() +
  theme(legend.position = "bottom",
        legend.key.width = unit(1.2, "cm"),
        legend.key.height = unit(0.3, "cm"),
        legend.title = element_text(size = 9),
        legend.title.position = "top")


# Latitude density: dataset points vs richness-weighted cell latitudes.
dens_df <- bind_rows(
  locs    %>% transmute(lat = Latitude, w = 1,        type = "Dataset locations"),
  rich_df %>% transmute(lat = y,        w = richness, type = "Species richness")
)

fills <- c("Dataset locations" = "lightpink",
           "Species richness"  = "steelblue")

dens_plot <- ggplot(dens_df, aes(y = lat, weight = w,
                                 fill = type, color = type)) +
  geom_density(alpha = 0.5, orientation = "y") +
  geom_hline(yintercept = c(23.5, -23.5),
             linetype = "dashed", color = "grey40", linewidth = 0.4) +
  scale_fill_manual(values = fills) +
  scale_color_manual(values = fills) +
  coord_cartesian(ylim = c(-60, 85), expand = FALSE) +
  labs(x = "Density", y = "Latitude") +
  theme_classic() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.direction = "vertical",
        legend.key.size = unit(0.4, "cm"))

combined <- map_plot + dens_plot + plot_layout(widths = c(3, 1))

ggsave(paste0(outDir, "global_distribution_map.png"),
       combined, width = 12, height = 5, dpi = 300, bg = "white")


t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()

rm(list = ls())