##%######################################################%##
#                                                          #
####           Projection probability plot              ####
#                                                          #
##%######################################################%##

# This script plots the mean probability of population increase by region and
# scenario, from the summary table saved by script 11.


# Directories.
inDir  <- "11_future_map/"
outDir <- "12_projection_probability_plot/"

if (!dir.exists(outDir)) dir.create(outDir)

# Load required libraries.
library(tidyverse)

# Read required data.
prob_tbl <- read_csv(paste0(inDir, "mean_probability.csv"))

panel_levels <- c("current", "ssp126", "ssp245", "ssp370", "ssp585")
panel_labels <- c("Hindcast\n2005–2025", "SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5")

grp_levels <- c("Global", "Non-tropical N", "Non-tropical S", "Tropical")
grp_labels <- c("Global", "Non-tropical (North)", "Non-tropical (South)", "Tropical")
grp_cols   <- c("Global" = "#1f2a3a", "Non-tropical N" = "#249e8b",
                "Non-tropical S" = "#1f6b2c", "Tropical" = "#de6330")

prob_tbl <- prob_tbl %>%
  mutate(x   = match(panel, panel_levels),
         grp = factor(grp, levels = grp_levels))

# End labels are pushed apart where lines finish too close together.
spread <- function(y, gap = 0.03) {
  o  <- order(y)
  ys <- y[o]
  for (i in seq_along(ys)[-1]) ys[i] <- max(ys[i], ys[i - 1] + gap)
  y[o] <- ys
  y
}

end_lab <- prob_tbl %>%
  filter(panel == "ssp585") %>%
  mutate(lab   = paste0(grp_labels[as.integer(grp)], "  n = ", n),
         lab_y = spread(mean_p))

p <- ggplot(prob_tbl, aes(x = x, y = mean_p, colour = grp)) +
  annotate("rect", xmin = 0.5, xmax = 1.5, ymin = -Inf, ymax = Inf,
           fill = "grey93") +
  geom_hline(yintercept = 0.5, linetype = "dashed",
             colour = "grey45", linewidth = 0.5) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.4) +
  geom_text(data = end_lab, aes(x = 5.15, y = lab_y, label = lab),
            hjust = 0, family = "Arial", size = 3.8) +
  annotate("segment", x = 2, xend = 5, y = 0.205, yend = 0.205,
           arrow = arrow(length = unit(2, "mm")), colour = "grey45") +
  annotate("text", x = 3.5, y = 0.185, label = "higher emissions",
           family = "Arial", size = 3.5, colour = "grey45") +
  scale_colour_manual(values = grp_cols, guide = "none") +
  scale_x_continuous(breaks = 1:5, labels = panel_labels) +
  scale_y_continuous(breaks = seq(0.3, 0.9, 0.1)) +
  coord_cartesian(xlim = c(0.5, 5), ylim = c(0.3, 0.9),
                  expand = FALSE, clip = "off") +
  labs(x = NULL, y = "Probability of population increase") +
  theme_classic(base_size = 12, base_family = "Arial") +
  theme(plot.margin = margin(8, 160, 45, 8))

# Save.
ggsave(paste0(outDir, "projection_probability.png"),
       p, width = 8, height = 5, dpi = 300, bg = "white")

rm(list = ls())
