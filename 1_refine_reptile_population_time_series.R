##%######################################################%##
#                                                          #
####         Refine reptile population time-series      ####
#                                                          #
##%######################################################%##

# This script takes the Living Planet Index (hereafter LPD) and the BioTIME database, selects those entries for
# reptiles, and organises the data for analyses.


# Directories.
dataDir <- "0_data/"
outDir <- "1_refine_reptile_population_time_series/"

if(!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir,"log.txt"))

t.start <- Sys.time()

print(t.start)

# Load required libraries.
library(tidyverse)

sessionInfo()


# Start with BioTIME.

# Read in "datasets" file.
biotime_datasets <- read_csv(paste0(dataDir, "datasets.csv"))

# Select only papers for reptiles.
# Papers were manually selected based on predefined criteria (see manuscript for details).
biotime_datasets <- biotime_datasets %>% filter(STUDY_ID == '275'|STUDY_ID == '306'|STUDY_ID == '674'|STUDY_ID == '678'|STUDY_ID == '708'|STUDY_ID == '807'|STUDY_ID == '835'|STUDY_ID == '839'|STUDY_ID == '319'|STUDY_ID == '381'|STUDY_ID == '599'|STUDY_ID == '658'|STUDY_ID == '761'|STUDY_ID == '836')

# Read in and subset "allrawdata" file to only include data for studies in biotime_datasets.
biotime_allrawdata <- read_csv(paste0(dataDir, "allrawdata.csv"))
biotime_allrawdata <- biotime_allrawdata %>% filter(STUDY_ID == '275'|STUDY_ID == '306'|STUDY_ID == '674'|STUDY_ID == '678'|STUDY_ID == '708'|STUDY_ID == '807'|STUDY_ID == '835'|STUDY_ID == '839'|STUDY_ID == '319'|STUDY_ID == '381'|STUDY_ID == '599'|STUDY_ID == '658'|STUDY_ID == '761'|STUDY_ID == '836')

# Read in and subset "species" file to only contain reptiles.
# For some species, class is 'Squamata' and not 'Reptilia' which is an obvious error.
# Fix it.
biotime_species <- read_csv(paste0(dataDir, "species.csv"))

biotime_species <- biotime_species %>%
  mutate(
    order = case_when(
      class == "Squamata" & is.na(order) ~ "Squamata",
      TRUE ~ order
    ),
    class = case_when(
      class == "Squamata" ~ "Reptilia",
      TRUE ~ class
    )
  )

biotime_species <- biotime_species %>% filter(class == 'Reptilia'|class == 'Squamata')

# Currently, some of the species in "biotime_allrawdata" are amphibians. Inner join with "biotime_species" to remove those species.
biotime_allrawdata <- biotime_allrawdata %>%
  inner_join(biotime_species)

# Drop unnecessary columns and change name.
biotime <- biotime_allrawdata %>%
  select(ABUNDANCE, LATITUDE, LONGITUDE, YEAR, STUDY_ID, GENUS:class)

# Add dataset name.
biotime <- biotime %>%
  mutate(Dataset="Biotime")


# Now for LPD.

# Read in "LPD_2024_public" file. 
LPD <- read_csv(paste0(dataDir, "LPD_2024_public.csv"))

# Subset terrestrial reptile species.
LPD <- LPD %>% filter(Class == 'Reptilia')
LPD <- LPD %>% filter(System == 'Terrestrial'|System == 'Freshwater')

# Remove unnecessary column & change binomial format.
LPD <- LPD %>%
  select(Binomial, Citation, Class, Order, Family, Genus, Species, Subspecies, Common_name, Location, Latitude, Longitude, `1950`:`2020`)
LPD <- LPD %>%
  mutate(Binomial = str_replace_all(Binomial, "_", " "))

# Add dataset name.
LPD <- LPD %>%
  mutate(Dataset="LPD")

# Change NULL (character) into NA.
LPD <- LPD %>%
  mutate(across(everything(), ~ ifelse(. == "NULL", NA, .)))

# Change year columns into numbers.
LPD <- LPD %>%
  mutate(across(`1950`:`2020`, as.numeric))

# Pivot long.
LPD <- LPD %>%
  pivot_longer(
    cols = `1950`:`2020`,
    names_to = "Year",
    values_to = "Abundance",
    names_transform = list(Year = as.integer)
  )


# Merge two datasets.
# Before merging, citations in both datasets were manually checked to filter out any overlaps.
# No overlap was found.

# Check column name / type.
biotime <- biotime %>%
  rename(
    Abundance = ABUNDANCE,
    Latitude = LATITUDE,
    Longitude = LONGITUDE,
    Year = YEAR,
    Genus = GENUS,
    Binomial = valid_name,
    Family = family,
    Order = order,
    Class = class,
    Citation = STUDY_ID
    )

sapply(biotime, class)
sapply(LPD, class)

biotime <- biotime %>%
  mutate(Citation = as.character(Citation))

# Fusion!
LPD_biotime <- bind_rows(LPD, biotime)

# Organise column order.
LPD_biotime <- LPD_biotime %>%
  select(Dataset, Citation, Latitude, Longitude, Location, Year, Class, Order, Family, Genus, Species, Subspecies, Common_name, Binomial, Abundance)

# Some records in the dataframe share the same year, coordinate, species (i.e., multiple records for same population in same year). 
# Average them so each population has one population size value per year.
LPD_biotime <- LPD_biotime %>%
  group_by(Dataset, Citation, Latitude, Longitude, Location, Year, 
           Class, Order, Family, Genus, Species, Subspecies, 
           Common_name, Binomial) %>%
  summarise(
    Abundance = if (all(is.na(Abundance))) NA_real_ else mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  )

# Remove time-series with only 1 year observation.
LPD_biotime <- LPD_biotime %>%
  group_by(Dataset, Citation, Binomial, Latitude, Longitude, Location, Subspecies) %>%
  filter(n_distinct(Year) > 1) %>%
  ungroup()

# Add time series ID.
LPD_biotime <- LPD_biotime %>%
  group_by(Dataset, Citation, Binomial, Latitude, Longitude, Location, Subspecies) %>%
  mutate(Time_series_id = cur_group_id()) %>%
  ungroup() %>%
  relocate(Time_series_id)


# Match taxonomy. 

# The reptile database.
rdb <- read_csv(paste0(dataDir, "reptile_checklist_2026_01.csv"))
rdb <- rdb %>%
  select(Species, sp_id)

LPD_biotime <- LPD_biotime %>% left_join(rdb, by = c("Binomial" = "Species"))
LPD_biotime <- LPD_biotime %>% 
  mutate(rdb_binomial = if_else(is.na(sp_id), NA_character_, Binomial),
         .before = sp_id)
LPD_biotime <- LPD_biotime %>% rename(rdb_id = sp_id)

missing_species <- LPD_biotime %>% 
  filter(is.na(rdb_binomial)) %>% 
  distinct(Binomial)

# Remove unusual rows and manually match unmatched species against The reptile database.
LPD_biotime <- LPD_biotime %>%
  filter(str_detect(Binomial, " "))
LPD_biotime <- LPD_biotime %>%
  filter(!str_detect(Binomial, "\\s+spp?\\.?$"))
LPD_biotime <- LPD_biotime %>%
  filter(Binomial != "Phalcoboenus chimango") # Bird species. Probably a miss input. 

LPD_biotime <- LPD_biotime %>% # Nomenclature changed into precise, up-to-date version
  mutate(rdb_binomial = case_when(
    Binomial == "Chrysemys picta-marginata"   ~ "Chrysemys picta",
    Binomial == "Emys blandingii"              ~ "Emydoidea blandingii",
    Binomial == "Elaphe emoryi"                ~ "Pantherophis emoryi",
    Binomial == "Neelaps bimaculatus"          ~ "Narophis bimaculatus",
    Binomial == "Neelaps calonotus"            ~ "Neelaps calonotos",
    Binomial == "Ctenotus lesueurii"           ~ "Ctenotus australis",
    Binomial == "Lucasium stenodactylum"       ~ "Lucasium stenodactylus",
    Binomial == "Taeniophallus occipitalis"    ~ "Adelphostigma occipitalis",
    Binomial == "Apostolepis aff. lineata"     ~ "Apostolepis lineata",
    Binomial == "Ameivula cf. ocellifer"       ~ "Ameivula ocellifera",
    Binomial == "Thamnodynastes strigatus"     ~ "Mesotes strigatus",
    Binomial == "Thamnodynastes hypoconia"     ~ "Dryophylax hypoconia",
    Binomial == "Tropidodipsas sartorii"       ~ "Geophis sartorii",
    Binomial == "Rena dissecta"                ~ "Rena dulcis",
    Binomial == "Geochelone gigantea"          ~ "Aldabrachelys gigantea",
    Binomial == "Ocadia sinensis"              ~ "Mauremys sinensis",
    Binomial == "Crocodylus johnsoni"          ~ "Crocodylus johnstoni",
    Binomial == "Kachuga trivittata"           ~ "Batagur trivittata",
    Binomial == "Callagur borneoensis"         ~ "Batagur borneoensis",
    Binomial == "Homopus signatus"             ~ "Chersobius signatus",
    Binomial == "Geochelone yniphora"          ~ "Astrochelys yniphora",
    Binomial == "Liodytes pygaea"              ~ "Seminatrix pygaea",
    Binomial == "Lygosoma bowringii"           ~ "Subdoluseps bowringii",
    TRUE ~ rdb_binomial   
  ))

# Now add species id from Reptile database
LPD_biotime <- LPD_biotime %>%
  left_join(rdb, 
            by = c("rdb_binomial" = "Species")) %>%
  mutate(rdb_id = coalesce(sp_id, rdb_id)) %>%
  select(-sp_id)

LPD_biotime <- LPD_biotime %>%
  relocate(Abundance, .after = last_col())

# Check for species that were unified after taxonomy matching. 
merge_candidates <- LPD_biotime %>%
  group_by(Dataset, Citation, Latitude, Longitude, Location, 
           Subspecies, Year, rdb_binomial) %>%
  filter(n_distinct(Binomial) > 1) %>%
  ungroup() # 0 found

nrow(merge_candidates)


# Calculate lambda from consecutive year pairs.
LPD_biotime <- LPD_biotime %>%
  arrange(Time_series_id, Year) %>%
  group_by(Time_series_id) %>%
  mutate(
    Abundance_prev = lag(Abundance),
    Year_prev = lag(Year),
    Lambda = if_else(
      (Year - Year_prev == 1) &
        !is.na(Abundance) & !is.na(Abundance_prev) &
        Abundance != 0 & Abundance_prev != 0 &
        Abundance != 1 & Abundance_prev != 1,
      log10(Abundance / Abundance_prev),
      NA_real_
    )
  ) %>%
  ungroup() %>%
  select(-Abundance_prev, -Year_prev)

LPD_biotime <- LPD_biotime %>%
  drop_na(Lambda)
LPD_biotime <- LPD_biotime %>%
  select(-Abundance)

# Check lambda distribution.
lamda_hist <- ggplot(LPD_biotime, aes(x = Lambda)) +
  geom_histogram(bins = 50, fill = "steelblue", color = "white") +
  coord_cartesian(xlim = c(-1, 1)) +
  labs(x = "Lambda", y = "Frequency") +
  theme_minimal() +
  theme(axis.title.x = element_text(margin = margin(t = 12)),
        axis.title.y = element_text(margin = margin(r = 12)))
  
lamda_hist

# Save prepared data & clean up.
ggsave(paste0(outDir, "lambda_hist.png"),
       lamda_hist, width = 6, height = 4, dpi = 300, bg = "white")
saveRDS(object = LPD_biotime, file = paste0(outDir, "LPD_biotime.rds"))

t.end <- Sys.time()

print(round(t.end - t.start,0))

sink()

rm(list = ls())
