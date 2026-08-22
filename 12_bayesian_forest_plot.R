##%######################################################%##
#                                                          #
####       Bayesian forest plot, PPC, diagnostics       ####
#                                                          #
##%######################################################%##

# This script produces the forest plot, PPC figure, and MCMC diagnostics plot, table
# for the main bayesian analyses.


# Directories.
dataDir <- "0_data/"
inDir   <- "6_bayesian_analyses/"
outDir  <- "12_bayesian_forest_plot/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(brms)
library(patchwork)

sessionInfo()

# Read required data.
fit_non      <- read_rds(paste0(inDir, "fit_non.rds"))
fit_non_D    <- read_rds(paste0(inDir, "fit_non_D.rds"))
fit_non_N    <- read_rds(paste0(inDir, "fit_non_N.rds"))
fit_tropic   <- read_rds(paste0(inDir, "fit_tropic.rds"))
fit_tropic_D <- read_rds(paste0(inDir, "fit_tropic_D.rds"))
fit_tropic_N <- read_rds(paste0(inDir, "fit_tropic_N.rds"))


var_order <- c("ΔAmax", "ΔAmin",
               "SDHW", "SDCS", "WDHW", "WDCS",
               "SNHW", "SNCS", "WNHW", "WNCS",
               "DHW", "DCS", "NHW", "NCS")

# Posterior mean + 67% / 95% CI on the model's native log10(λ) scale.
# Categorical coefs come back as e.g. SDHWY; strip trailing Y to recover the variable name.
extract_fx <- function(fit, label) {
  fx <- fixef(fit, probs = c(0.025, 1/6, 5/6, 0.975))
  fx <- fx[rownames(fx) != "Intercept", , drop = FALSE]
  nm <- rownames(fx)
  nm <- ifelse(nm %in% c("ΔAmax", "ΔAmin"), nm, sub("Y$", "", nm))
  tibble(
    model = label,
    var   = nm,
    est   = fx[, "Estimate"],
    lo95  = fx[, 3],
    lo67  = fx[, 4],
    hi67  = fx[, 5],
    hi95  = fx[, 6]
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

# Build a single forest sub-plot for a chosen subset of variables.
# Separate cont vs binary plots give each subset its own x scale.
plot_forest_sub <- function(df, vars_subset,
                            x_label = NULL, show_strip = TRUE) {
  df_sub <- df %>% filter(var %in% vars_subset)
  vars   <- intersect(var_order, df_sub$var)

  # Symmetric xlim around 0 so the dashed zero line sits at panel center,
  # aligning vertically across continuous and binary sub-plots.
  abs_max <- max(abs(c(df_sub$lo95, df_sub$hi95)), na.rm = TRUE)
  xlim    <- c(-1, 1) * abs_max * 1.05

  df_sub <- df_sub %>% mutate(
    var   = factor(var,   levels = rev(vars)),
    model = factor(model, levels = c("All", "Diurnal", "Nocturnal"))
  )

  # Thick bar = 67% CI (~ ±1 SD of posterior), thin bar = 95% CI (tails).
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

# Tight box around section label, drawn via geom_label.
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

# Height units: ~1.2 per cont/binary row of vars + ~0.8 per title block.
combined <- title_block("Non-tropic") /
              parts_non$cont / parts_non$bin /
            title_block("Tropic") /
              parts_tropic$cont / parts_tropic$bin +
  plot_layout(heights = c(0.8,
                          parts_non$n_cont   + 0.8, parts_non$n_bin,
                          0.8,
                          parts_tropic$n_cont + 0.8, parts_tropic$n_bin))

ggsave(paste0(outDir, "bayesian_forest.png"),
       combined, width = 11, height = 10, dpi = 300, bg = "white")

# PPC: 2 rows (Non-tropic / Tropic) x 3 cols (All / Diurnal / Nocturnal).
make_ppc <- function(fit, title) {
  pp_check(fit, ndraws = 100) +
    labs(title = title, x = "Lambda", y = "Density") +
    theme_classic() +
    theme(plot.title = element_text(face = "bold", size = 10),
          plot.margin = margin(t = 12, r = 4, b = 4, l = 4)) +
    coord_cartesian(clip = "off")
}

ppc_combined <-
  (make_ppc(fit_non,      "Non-tropic: All") +
   make_ppc(fit_non_D,    "Non-tropic: Diurnal") +
   make_ppc(fit_non_N,    "Non-tropic: Nocturnal")) /
  (make_ppc(fit_tropic,   "Tropic: All") +
   make_ppc(fit_tropic_D, "Tropic: Diurnal") +
   make_ppc(fit_tropic_N, "Tropic: Nocturnal")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(paste0(outDir, "ppc.png"),
       ppc_combined, width = 12, height = 7, dpi = 300, bg = "white")

# Trace plots (hairy caterpillar): fixed-effect parameters.
make_trace <- function(fit, title) {
  pars <- variables(fit)
  pars <- pars[startsWith(pars, "b_")]
  arr  <- as.array(fit)[, , pars, drop = FALSE]
  dimnames(arr)[[3]] <- sub("Y$", "", sub("^b_", "", dimnames(arr)[[3]]))
  bayesplot::mcmc_trace(arr) +
    ggtitle(title) +
    theme_classic(base_size = 8) +
    theme(plot.title      = element_text(face = "bold", size = 10),
          legend.position = "none")
}

trace_non <-
  make_trace(fit_non,   "Non-tropic: All") /
  make_trace(fit_non_D, "Non-tropic: Diurnal") /
  make_trace(fit_non_N, "Non-tropic: Nocturnal")

ggsave(paste0(outDir, "trace_non.png"),
       trace_non, width = 12, height = 18, dpi = 300, bg = "white")

trace_tropic <-
  make_trace(fit_tropic,   "Tropic: All") /
  make_trace(fit_tropic_D, "Tropic: Diurnal") /
  make_trace(fit_tropic_N, "Tropic: Nocturnal")

ggsave(paste0(outDir, "trace_tropic.png"),
       trace_tropic, width = 12, height = 14, dpi = 300, bg = "white")

# MCMC diagnostics table: Rhat, Bulk_ESS, Tail_ESS for all parameters.
extract_diagnostics <- function(fit, label) {
  fx <- as.data.frame(summary(fit)$fixed) %>%
    rownames_to_column("Parameter") %>%
    select(Parameter, Rhat, Bulk_ESS, Tail_ESS) %>%
    mutate(Type = "Fixed effect")

  re_list <- summary(fit)$random
  re_df <- bind_rows(lapply(names(re_list), function(nm) {
    as.data.frame(re_list[[nm]]) %>%
      rownames_to_column("Parameter") %>%
      select(Parameter, Rhat, Bulk_ESS, Tail_ESS) %>%
      mutate(Type = paste0("Random (", nm, ")"))
  }))

  sp <- as.data.frame(summary(fit)$spec_pars) %>%
    rownames_to_column("Parameter") %>%
    select(Parameter, Rhat, Bulk_ESS, Tail_ESS) %>%
    mutate(Type = "Sigma")

  bind_rows(fx, re_df, sp) %>%
    mutate(Model = label, .before = everything())
}

diag_tbl <- bind_rows(
  extract_diagnostics(fit_non,      "Non-tropic: All"),
  extract_diagnostics(fit_non_D,    "Non-tropic: Diurnal"),
  extract_diagnostics(fit_non_N,    "Non-tropic: Nocturnal"),
  extract_diagnostics(fit_tropic,   "Tropic: All"),
  extract_diagnostics(fit_tropic_D, "Tropic: Diurnal"),
  extract_diagnostics(fit_tropic_N, "Tropic: Nocturnal")
) %>%
  mutate(Rhat     = round(Rhat, 3),
         Bulk_ESS = round(Bulk_ESS),
         Tail_ESS = round(Tail_ESS))

write_csv(diag_tbl, paste0(outDir, "mcmc_diagnostics.csv"))

cat("\n=== MCMC diagnostics summary ===\n")
cat(sprintf("  Max Rhat:          %.3f\n", max(diag_tbl$Rhat,     na.rm = TRUE)))
cat(sprintf("  Min Bulk_ESS:      %d\n",   min(diag_tbl$Bulk_ESS, na.rm = TRUE)))
cat(sprintf("  Min Tail_ESS:      %d\n",   min(diag_tbl$Tail_ESS, na.rm = TRUE)))


# Clean up.
t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())
