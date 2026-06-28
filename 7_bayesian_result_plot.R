##%######################################################%##
#                                                          #
####                Bayesian result plot                ####
#                                                          #
##%######################################################%##

# This script produces the result plot for the main bayesian analyses.


# Directories.
dataDir <- "0_data/"
inDir   <- "6_bayesian_analyses/"
outDir  <- "7_bayesian_result_plot/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(brms)
library(patchwork)

sessionInfo()

# Load required data
fit_non      <- read_rds(paste0(inDir, "fit_non.rds"))
fit_non_D    <- read_rds(paste0(inDir, "fit_non_D.rds"))
fit_tropic   <- read_rds(paste0(inDir, "fit_tropic.rds"))
fit_tropic_D <- read_rds(paste0(inDir, "fit_tropic_D.rds"))

# Lambda to population change (%).
pct <- function(l) (10^l - 1) * 100

# Keep only significant fixed effects (i.e., 95% CI does not overlap 0). 
var_order <- c("ΔAmax", "ΔAmin",
               "SNCS", "WDCS", "SDHW", "SDCS", "WDHW", "SNHW", "WNHW", "WNCS",
               "DHW", "DCS", "NHW", "NCS")

sig_vars <- function(fit) {
  fx <- fixef(fit)
  fx <- fx[rownames(fx) != "Intercept", , drop = FALSE]
  keep <- fx[, "Q2.5"] > 0 | fx[, "Q97.5"] < 0
  nm <- rownames(fx)[keep]
  nm <- ifelse(nm %in% c("ΔAmax", "ΔAmin"), nm, sub("Y$", "", nm))
  nm[order(match(nm, var_order))]
}

continuous_vars <- c("ΔAmax", "ΔAmin")

plot_var <- function(fit, var, letter, show_ylab = TRUE, xlim = NULL) {
  ce <- conditional_effects(fit, effects = var)[[var]]
  tag_x <- if (letter == "G") 0.25
           else if (show_ylab) 0.27
           else 0.19
  p <- ggplot(ce, aes(x = .data[[var]], y = pct(estimate__))) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    scale_y_continuous(expand = expansion(mult = c(0.25, 0.10))) +
    labs(x = var,
         y = if (show_ylab) "Population change (%)" else NULL,
         tag = letter) +
    theme_classic() +
    theme(plot.tag = element_text(face = "bold"),
          plot.tag.position = c(tag_x, 0.96),
          axis.title.x = element_text(size = 12, face = "bold"),
          axis.title.y = element_text(size = 12, face = "bold", margin = margin(r = 8)))

  if (var %in% continuous_vars) {
    p + geom_ribbon(aes(ymin = pct(lower__), ymax = pct(upper__)),
                    fill = "firebrick", alpha = 0.25) +
        geom_line(color = "firebrick", linewidth = 0.7) +
        scale_x_continuous(
          limits = xlim,
          breaks = function(lim) {
            b <- scales::extended_breaks(n = 5)(lim)
            if (is.null(xlim)) b else b[b >= xlim[1] & b <= xlim[2]]
          })
  } else {
    p + geom_linerange(aes(ymin = pct(lower__), ymax = pct(upper__)),
                       color = "firebrick", linewidth = 1) +
        geom_point(color = "firebrick", size = 2)
  }
}


subsets <- list(
  "non-tropic (all)"     = fit_non,
  "non-tropic (Diurnal)" = fit_non_D,
  "tropic (all)"         = fit_tropic,
  "tropic (Diurnal)"     = fit_tropic_D
)

cat("\n=== Significant variables ===\n")
for (lbl in names(subsets))
  cat(sprintf("  %s: %s\n", lbl,
              paste(sig_vars(subsets[[lbl]]), collapse = ", ")))


# Per continuous variable, compute combined data range across all panels
# where it is significant, so the same variable shares identical x limits
# (and therefore identical ticks) across panels.
cont_xlim_map <- setNames(lapply(continuous_vars, function(v) {
  rngs <- lapply(subsets, function(fit) {
    if (v %in% sig_vars(fit)) {
      range(conditional_effects(fit, effects = v)[[v]][[v]], na.rm = TRUE)
    } else NULL
  })
  rngs <- rngs[!sapply(rngs, is.null)]
  if (length(rngs) == 0) return(NULL)
  c(min(sapply(rngs, `[`, 1)), max(sapply(rngs, `[`, 2)))
}), continuous_vars)

ncol <- 3
plots <- list()
i <- 1
for (lbl in names(subsets)) {
  for (v in sig_vars(subsets[[lbl]])) {
    plots[[i]] <- plot_var(subsets[[lbl]], v, LETTERS[i],
                           show_ylab = ((i - 1) %% ncol) == 0,
                           xlim = cont_xlim_map[[v]])
    i <- i + 1
  }
}

combined <- wrap_plots(plots, ncol = ncol)


# Save prepared data & clean up.
ggsave(paste0(outDir, "bayesian_results.png"),
       combined,
       width = 9, height = 3 * ceiling(length(plots) / ncol),
       dpi = 300, bg = "white")


t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
