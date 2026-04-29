##%######################################################%##
#                                                          #
####                     Future map                     ####
#                                                          #
##%######################################################%##

# This script produces the future map plot for 2030-2050.

# Directories.
dataDir <- "0_data/"
inDir  <- "/"
outDir  <- "10_future_map/"

if (!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

# Load required libraries.
library(tidyverse)

sessionInfo()








