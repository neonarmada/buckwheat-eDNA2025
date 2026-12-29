p_load(sf, ggplot2, tidyverse, lme4, MuMIn, corrr)
set.seed(123)

# Function Import
source("R/01_load-data_functions.R")
source("R/02_clean-data_functions.R")

# Landscape Data Analysis ====
# LandUse Area
landuse_raw <- landuse_dir("data/b4/raw/landscape/landuse/")
landuse_sum <- landuse_raw %>%
  mutate(processed = map(data, areasum))
landuse_forest <- landuse_sum %>%
  separate_wider_delim(Site, delim = "_", names = c("Site", "range")) %>%
  mutate(range = str_remove_all(range,"[:alpha:]") %>% as.numeric()) %>%
  get_forestarea()

evi_all <- landsat_dir("data/b4/raw/landscape/EVI/")
ndvi_all <-landsat_dir("data/b4/raw/landscape/NDVI/")
savi_all <-landsat_dir("data/b4/raw/landscape/SAVI/")

forest_data <- combine_landscape(landuse_forest, EVI = evi_all, NDVI = ndvi_all, SAVI = savi_all)

# Insect Data ====
clean_traptab <- function(x) {
  x %>%
    mutate(Hemiptera = Homoptera + Hemiptera + Aphid) %>%
    select(-Homoptera, -Aphid) %>%
    rownames_to_column("TrapID") %>%
    mutate(Site = str_sub(TrapID, start = 1, end = 1)) %>%
    mutate(Colour = str_sub(TrapID, start = -1, end = -1)) %>%
    replace_site() %>%
    unite(Site, Colour, col = "TrapID", sep = "_") %>%
    select(TrapID, everything()) %>%
    column_to_rownames("TrapID")
}

insect <- trap_table %>%
  clean_traptab()
abun <- insect %>%
  rownames_to_column("TrapID") %>%
  separate_wider_delim(TrapID, "_", names = c("Site", "Colour")) %>%
  group_by(Site) %>%
  summarise(sum = sum(across(where(is.numeric)))) %>%
  select(Site, sum)
landscape_abun <- forest_data %>%
  group_by(Site) %>%
  nest() %>%
  right_join(abun, by = "Site") %>%
  unnest(data) %>%
  arrange(range)

# ForestArea, EVI, NDVI, SAVI shows very high correlation
# leads to multicolinearity. At >500m, correlation indices
# are 0.9 for landscape variables. Either, a) use a range =
# 200m or less, or b) only use one variable, or c) combine/
# normalise index into one (via PCA or Ridge/Lasso regression).
landscape_abun %>%
  group_by(range) %>%
  group_split() %>%
  setNames(paste0("range_", unique(landscape_abun$range))) %>%
  map(select, -range) %>%
  map(correlate)

models <- landscape_abun %>%
  group_by(range) %>%
  group_split() %>%
  setNames(paste0("range_", unique(landscape_abun$range))) %>%
  map(function(x) {
    lm(sum ~ + SAVI, data = x, na.action = na.fail)
    })

model_sel <- do.call(model.sel, c(models, list(rank = "AICc")))

model_sel %>%
  as.data.frame() %>%
  rownames_to_column("ranges") %>%
  write_csv("output/AOVTables/landscape_modelsel_insects.csv")
# SAVI: 500m

# Airborne Microbe ====
bac_abun <- read_delim("data/processed/MicroCommunityData/bacteria_silva_otutab.tsv") %>%
  clean_sampleID() %>%
  group_by(Site) %>%
  summarise(sum = sum(across(where(is.numeric)))) %>%
  select(Site, sum)

landscape_bac <- forest_data %>%
  group_by(Site) %>%
  nest() %>%
  inner_join(bac_abun, by = "Site") %>%
  unnest(data) %>%
  arrange(range)

fun_otutab <- read_delim("data/processed/MicroCommunityData/fungi_unite_otutab.tsv") %>%
  clean_sampleID()

(community_otu > 0) * 1L



