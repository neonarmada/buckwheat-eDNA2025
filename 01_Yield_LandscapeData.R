p_load(sf, ggplot2, tidyverse, lme4, MuMIn)
set.seed(123)

# Data Import
source("R/01_Yield-Landscape_functions.R")

# Landscape Data Analysis ====
# LandUse Area
landuse_raw <- landuse_dir("data/raw/landscape/landuse/")
landuse_sum <- landuse_raw %>%
  mutate(processed = map(data, areasum))
landuse_forest <- landuse_sum %>%
  separate_wider_delim(Site, delim = "_", names = c("Site", "range")) %>%
  mutate(range = str_remove_all(range,"[:alpha:]") %>% as.numeric()) %>%
  get_forestarea()

evi_dat <- landsat_dir("data/raw/landscape/EVI/")
ndvi_dat <-landsat_dir("data/raw/landscape/NDVI/")
savi_dat <-landsat_dir("data/raw/landscape/SAVI/")
  
forest_data <- combine_landscape(landuse_forest, EVI = evi_dat, NDVI = ndvi_dat, SAVI = savi_dat)
  
forest_500m <- forest_data  %>%  
  filter(range == 500) %>%
  select(Site, SAVI)

# Yield Analysis ====
# Linear Model
flower_dat <- inflo_data %>%
  drop_na()
lm00 <- lm(Flower ~ Length + Width + Length_sq + Width_sq, data = flower_dat, na.action = na.fail)
summary(lm00)
anova(lm00) 
dredge(lm00) # Length, Width, Width_sq is significant

# Calculating flower estimates based on LM
inflo_mixed <- combine_lm(inflo_data, lm00)

# total number of flowers per individual
inflo_sum <- inflo_mixed %>%
  group_by(PlantID) %>%
  summarise(mixed = sum(mixed))

# Calculating ES indices
plant_data <- plant_yield(plant_traits, seed_data, inflo_sum) %>%
  replace_site() %>%
  select(PlantID, Site, Morph, FertRate, SeedSet, HerbivRate)

# Combining Sample Data ====
variety_dat2 <- replace_site(variety_dat) %>%
  select(Site, Variety, SiteYield)

collected_data <- yield_landscape(plant_data, forest_500m, variety_dat2) %>%
  rename(ForestArea = SAVI)

# Export
write_csv(plant_data, file = "data/processed/PlantData_v1.csv")
write_csv(forest_data, file = "data/processed/LandscapeData_v1.csv")
write_csv(collected_data, file = "data/processed/CollectedData_v11.csv")
