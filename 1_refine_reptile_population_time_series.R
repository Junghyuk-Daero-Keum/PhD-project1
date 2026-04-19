##%######################################################%##
#                                                          #
####         Refine reptile population time-series      ####
#                                                          #
##%######################################################%##

# This script takes the Living Planet Index (hereafter LPD) and the BioTIME database, selects those entries for
# reptiles, and organises the data for analyses.

# directories
dataDir <- "0_data/"
outDir <- "1_refine_reptile_population_time_series/"

if(!dir.exists(outDir)) dir.create(outDir)

# sink(paste0(outDir,"log.txt"))

t.start <- Sys.time()

print(t.start)

# load required libraries
library(tidyverse)
library(rgbif)

sessionInfo()


# Start with BioTIME

# Read in "datasets" file 
biotime_datasets <- read_csv(paste0(dataDir, "datasets.csv"))

# Select only papers for reptiles
# Papers were manually selected based on predefined criteria (see manuscript for details)
biotime_datasets <- biotime_datasets %>% filter(STUDY_ID == '275'|STUDY_ID == '306'|STUDY_ID == '674'|STUDY_ID == '678'|STUDY_ID == '708'|STUDY_ID == '807'|STUDY_ID == '835'|STUDY_ID == '839'|STUDY_ID == '319'|STUDY_ID == '381'|STUDY_ID == '599'|STUDY_ID == '658'|STUDY_ID == '761'|STUDY_ID == '836')

# Read in and subset "allrawdata" file to only include data for studies in biotime_datasets.
biotime_allrawdata <- read_csv(paste0(dataDir, "allrawdata.csv"))
biotime_allrawdata <- biotime_allrawdata %>% filter(STUDY_ID == '275'|STUDY_ID == '306'|STUDY_ID == '674'|STUDY_ID == '678'|STUDY_ID == '708'|STUDY_ID == '807'|STUDY_ID == '835'|STUDY_ID == '839'|STUDY_ID == '319'|STUDY_ID == '381'|STUDY_ID == '599'|STUDY_ID == '658'|STUDY_ID == '761'|STUDY_ID == '836')

# Read in and subset "species" file to only contain reptiles 
# For some species, class is 'Squamata' and not 'Reptilia' which is an obvious error.
biotime_species <- read_csv(paste0(dataDir, "species.csv"))
biotime_species <- biotime_species %>% filter(class == 'Reptilia'|class == 'Squamata')

# Currently, some of the species in "biotime_allrawdata" are amphibians. Inner join with "biotime_species" to remove those species.
biotime_allrawdata <- biotime_allrawdata %>%
  inner_join(biotime_species)

# Drop unnecessary columns and change name.
biotime <- biotime_allrawdata %>%
  select(ABUNDANCE, LATITUDE, LONGITUDE, YEAR, STUDY_ID, GENUS:class)

# Add dataset name
biotime <- biotime %>%
  mutate(Dataset="Biotime")


# Now for LPD

# Read in "LPD_2024_public" file 
LPD <- read_csv(paste0(dataDir, "LPD_2024_public.csv"))

# Subset terrestrial reptile species
LPD <- LPD %>% filter(Class == 'Reptilia')
LPD <- LPD %>% filter(System == 'Terrestrial'|System == 'Freshwater')

# Remove unnecessary column & change binomial format
LPD <- LPD %>%
  select(Binomial, Citation:Location, Latitude, Longitude, `1950`:`2020`)
LPD <- LPD %>%
  mutate(Binomial = str_replace_all(Binomial, "_", " "))

# Add dataset name
LPD <- LPD %>%
  mutate(Dataset="LPD")


# Merge two datasets
# Before merging, citations in both datasets were manually checked to filter out any overlaps.
# No overlap was found.

# test <- erase

# sink()


