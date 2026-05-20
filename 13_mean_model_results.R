##%######################################################%##
#                                                          #
####                 Mean model results                 ####
#                                                          #
##%######################################################%##

# This script produces the forest plot, PPC figure, and MCMC diagnostics table
# for the bayesian analyses for the mean model.

# Directories.
dataDir <- "0_data/"
inDir  <- "8_mean_model_comparison/"
outDir  <- "13_mean_model_results/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)
library(brms)
library(patchwork)

sessionInfo()


# Read fitA_* from script 8.
fitA_non      <- read_rds(paste0(inDir, "fitA_non.rds"))
fitA_non_D    <- read_rds(paste0(inDir, "fitA_non_D.rds"))
fitA_non_N    <- read_rds(paste0(inDir, "fitA_non_N.rds"))
fitA_tropic   <- read_rds(paste0(inDir, "fitA_tropic.rds"))
fitA_tropic_D <- read_rds(paste0(inDir, "fitA_tropic_D.rds"))
fitA_tropic_N <- read_rds(paste0(inDir, "fitA_tropic_N.rds"))


# Forest plot.
# ΔAmean is the only fixed effect, so all 6 models go into a single panel.
pct <- function(l) (10^l - 1) * 100

extract_fx_mean <- function(fit, label) {
  fx <- fixef(fit, probs = c(0.025, 0.165, 0.835, 0.975))
  fx <- fx[rownames(fx) == "ΔAmean", , drop = FALSE]
  tibble(
    model = label,
    est   = pct(fx[, "Estimate"]),
    lo95  = pct(fx[, "Q2.5"]),
    lo67  = pct(fx[, "Q16.5"]),
    hi67  = pct(fx[, "Q83.5"]),
    hi95  = pct(fx[, "Q97.5"])
  )
}

forest_tbl <- bind_rows(
  extract_fx_mean(fitA_non,      "Non-tropic: All"),
  extract_fx_mean(fitA_non_D,    "Non-tropic: Diurnal"),
  extract_fx_mean(fitA_non_N,    "Non-tropic: Nocturnal"),
  extract_fx_mean(fitA_tropic,   "Tropic: All"),
  extract_fx_mean(fitA_tropic_D, "Tropic: Diurnal"),
  extract_fx_mean(fitA_tropic_N, "Tropic: Nocturnal")
) %>%
  mutate(model = factor(model, levels = rev(model)))

forest_plot <- ggplot(forest_tbl, aes(x = est, y = model)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_linerange(aes(xmin = lo95, xmax = hi95),
                 color = "firebrick", linewidth = 0.4) +
  geom_linerange(aes(xmin = lo67, xmax = hi67),
                 color = "firebrick", linewidth = 1.4) +
  geom_point(color = "firebrick", size = 2) +
  labs(x = "Posterior coefficient of ΔAmean (%)", y = NULL) +
  theme_classic() +
  theme(axis.title.x = element_text(face = "bold", size = 12, margin = margin(t = 8)),
        axis.text.y  = element_text(size = 11, face = "bold"))

ggsave(paste0(outDir, "mean_model_forest.png"),
       forest_plot, width = 7, height = 5, dpi = 300, bg = "white")


# PPC.
make_ppc <- function(fit, title) {
  pp_check(fit, ndraws = 100) +
    labs(title = title, x = "Lambda", y = "Density") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 10),
          legend.position = "none",
          plot.margin     = margin(t = 12, r = 4, b = 4, l = 4)) +
    coord_cartesian(clip = "off")
}

ppc_combined <-
  (make_ppc(fitA_non,      "Non-tropic: All") +
   make_ppc(fitA_non_D,    "Non-tropic: Diurnal") +
   make_ppc(fitA_non_N,    "Non-tropic: Nocturnal")) /
  (make_ppc(fitA_tropic,   "Tropic: All") +
   make_ppc(fitA_tropic_D, "Tropic: Diurnal") +
   make_ppc(fitA_tropic_N, "Tropic: Nocturnal"))

ggsave(paste0(outDir, "mean_model_ppc.png"),
       ppc_combined, width = 12, height = 7, dpi = 300, bg = "white")


# MCMC diagnostics table.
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
  extract_diagnostics(fitA_non,      "Non-tropic: All"),
  extract_diagnostics(fitA_non_D,    "Non-tropic: Diurnal"),
  extract_diagnostics(fitA_non_N,    "Non-tropic: Nocturnal"),
  extract_diagnostics(fitA_tropic,   "Tropic: All"),
  extract_diagnostics(fitA_tropic_D, "Tropic: Diurnal"),
  extract_diagnostics(fitA_tropic_N, "Tropic: Nocturnal")
) %>%
  mutate(Rhat     = round(Rhat, 3),
         Bulk_ESS = round(Bulk_ESS),
         Tail_ESS = round(Tail_ESS))

write_csv(diag_tbl, paste0(outDir, "mean_model_diagnostics.csv"))

cat("\n=== MCMC diagnostics summary ===\n")
cat(sprintf("  Max Rhat:     %.3f\n", max(diag_tbl$Rhat,     na.rm = TRUE)))
cat(sprintf("  Min Bulk_ESS: %d\n",   min(diag_tbl$Bulk_ESS, na.rm = TRUE)))
cat(sprintf("  Min Tail_ESS: %d\n",   min(diag_tbl$Tail_ESS, na.rm = TRUE)))


# Clean up.
t.end <- Sys.time()

print(round(t.end - t.start, 0))

sink()

rm(list = ls())