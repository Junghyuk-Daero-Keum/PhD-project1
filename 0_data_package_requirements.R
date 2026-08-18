##%######################################################%##
#                                                          #
####               Data package requirements            ####
#                                                          #
##%######################################################%##

# This script details all of the datasets and R packages required to 
# run the analyses associated with the paper by Keum et al on the
# effects of climate change variables on reptile population trends.

outDir <- "0_data_package_requirements/"

if(!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir,"log.txt"))

t.start <- Sys.time()

print(t.start) 

# Scripts are numbered sequentially from 0.
# Each script is accompanied by a folder of the same name containing its outputs;
# Excluding this script which creates an additional folder for data.


############ 1. Data source ############

# Datasets used in this paper can be found from the following webpages.

# Living Planet Index - Population time-series
# https://www.livingplanetindex.org/data_portal

# BioTIME - Population time-series
# https://biotime.st-andrews.ac.uk/getFullDownload.php

# CPC Global Unified Temperature - Past climate record
# https://psl.noaa.gov/data/gridded/data.cpc.globaltemp.html

# NASA Earth Exchange Global Daily Downscaled Projections - Future climate projection model
# https://www.nccs.nasa.gov/services/data-collections/land-based-products/nex-gddp-cmip6?utm_source=chatgpt.com

# SquamBase - Squamate trait data
# https://doi.org/10.1111/geb.13812

# ReptTraits - Reptile trait data
# https://doi.org/10.1038/s41597-024-03079-5

# THE REPTILE DATABASE - Reptile taxanomy
# http://www.reptile-database.org/data/

# The Global Assessment of Reptile Distributions (GARD) - Reptile distribution data
# http://www.gardinitiative.org/


############ 2. Data to be used ############

# The datasets listed above are often large. And contain many files. 
# The specific files to be extracted are detailed below.
# Extracted files should be saved in the 0_data/ folder defined below.

# Living Planet Index
# "LPD_2024_public.csv" single file

# BioTIME
# Download the SQL file listed under the Full database entry.
# From the SQL file, extract the following files: "abundance.csv", "allrawdata.csv", "datasets.csv", and "species.csv".

# CPC Global Unified Temperature
# "tmax.1979.nc" - "tmax.2025.nc" for daily maximum temperature
# "tmin.1979.nc" - "tmin.2025.nc" for daily minimum temperature

# NASA Earth Exchange Global Daily Downscaled Projections
# For this dataset, online processing was considered more efficient than downloading the data locally.
# Further details are provided in the relevant script.

# SquamBase
# "Supplementary_Table_S1_-_squamBase1.xlsx" single file
# Convert into csv. file

# ReptTraits
# "ReptTraits dataset v1-2.xlsx" single file
# Convert into csv. file

# THE REPTILE DATABASE
# "Reptile species checklist 25 Jan 2026"
# Convert into csv. file

# GARD
# "Gard_1_7_ranges.shp", "Gard_1_7_ranges.shx", "Gard_1_7_ranges.dbf", "Gard_1_7_ranges.prj" files
# https://datadryad.org/dataset/doi:10.5061/dryad.9cnp5hqmb


datadir <- "0_data/"

if(!dir.exists(datadir)) dir.create(datadir)

# Daily maximum and minimum temperature data from CPC are stored separately in the tmax/ and tmin/ folders within 0_data/.

# To see a list of all R packages used in this work, please run the following code from a 
# working directory containing all scripts:
library(renv) 
pckgs <- unique(dependencies(getwd()))
unique(pckgs$Package)

pckg_names <- sort(unique(pckgs$Package))
pckg_versions <- data.frame(
  package = pckg_names,
  version = sapply(pckg_names, function(p) as.character(packageVersion(p)))
)
print(pckg_versions, row.names = FALSE)

sessionInfo()

t.end <- Sys.time()

print(round(t.end - t.start,0))

sink()
