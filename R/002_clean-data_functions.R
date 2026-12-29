p_load(tidyverse, phyloseq)
set.seed(123)

# Landscape Analysis ====
# Site Letter to Code
site_key <- tribble(
  ~from, ~to,
  "A", "SJ",
  "B", "SW",
  "C", "UN",
  "D", "SG",
  "E", "UB",
  "F", "TH",
) %>%
  mutate(to = as.character(to))

# Function: Replacing vague B4 site names
replace_site <- function(x) {
  x %>%
    mutate(Site = replace_values(Site,
      from = site_key$from,
      to = site_key$to
    ))
}

# Land-use lookup table (code -> land use type)
landuse_key <- tribble(
  ~from, ~to,
  "100", "Farmland",
  "200", "OtherFarmland",
  "500", "Forest",
  "600", "Wasteland",
  "700", "Building",
  "901", "Road",
  "902", "Railway",
  "1000", "OtherLand",
  "1100", "Freshwater",
  "1400", "Beach",
  "1500", "Seawater",
  "1600", "GolfCourse",
  "0000", "OutsideAnalysis"
) %>%
  mutate(from = as.character(from)) # force codes as characters

# Function: Adding Site Name to table, Sums of Area by code, area proportion
areasum <- function(x) {
  x %>%
    mutate(LandUseCode = as.integer(L03b_002)) %>% # to strip leading zeros (uniniform data values)
    mutate(LandUseCode = as.character(LandUseCode)) %>% # format codes as characters to match look up table
    group_by(LandUseCode) %>%
    summarise(area_sums = sum(Area, na.rm = TRUE)) %>%
    mutate(LandUseType = replace_values(LandUseCode,
      from = landuse_key$from,
      to = landuse_key$to
    )) %>%
    select(LandUseType, area_sums) %>%
    mutate(AreaProp = area_sums / sum(area_sums))
}

get_forestarea <- function(x) {
  x %>%
    select(Site, range, processed) %>%
    unnest(processed) %>%
    filter(LandUseType == "Forest") %>%
    mutate(ForestArea = AreaProp)
}

combine_landscape <- function(land_use, ...) {
  index <- list(...)
  names <- names(index)
  
  if (is.null(names) || any(names == "")) {
    stop("Name each index argument, e.g. EVI = evi_dat")
  }
  
  indices <- map2(index, names,
                  function(indx,nms)
                    indx %>%
                    rename("{nms}" := `_mean`))
  
  c(list(land_use), indices) %>%
    reduce(full_join, by= c("Site", "range")) %>%
    select(Site, range, ForestArea, all_of(names(indices))) %>%
    replace(is.na(.), 0)
}

# 01_YieldData ====




# 02_eDNACommunityData ====







