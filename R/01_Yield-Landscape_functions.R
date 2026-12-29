## 1-1 Load Data Functions ====
variety_dat <- read_csv("data/raw/LocationData2024_v1.csv")

inflo_data <- read_csv("data/raw/inflodat2024_v1.csv")
plant_traits <- read_csv("data/raw/PlantTraits2024_v1.csv")
seed_data <- read_csv("data/raw/SeedData2024_v1.csv")

tibbl_area <- function(file_dir) { # turns all csv files in the QGIS landscape directory and outputs it as a nested tibble
  # looks for csv files in the directory
  files <- list.files(file_dir, pattern = "\\.csv$", full.names = TRUE) #  \\ : to escape the period (.) as a special character; $ : end of the string
  
  # applies read csv function to all files in directory
  results <- lapply(files, read_csv)
  
  # adds Site Name to data
  names(results) <- str_to_upper(
    str_remove(
      file_path_sans_ext(basename(files)),
      pattern = "^area_"
    )
  )
  
  # creates a nested tibble for analysis
  tibble(
    Site = names(results),
    data = results
  )
}

landuse_dir <- function(dir) {
  landuse_data <- list.files(dir, full.names = TRUE) %>%
    lapply(tibbl_area)
  
  tibble(data = landuse_data) %>%
    unnest(data)
}

landsat_dir <- function(dir) {
  files <- list.files(dir, full.names = TRUE) %>%
    map(read_csv)
  
  names(files) <- list.files(dir, full.names = FALSE) %>%
    str_remove(".csv") %>%
    str_remove("HLS_")
  
  tibble(data = files, label = names(files)) %>%
    separate_wider_delim(label, delim = "_", names = c("type", "range")) %>%
    mutate(range = str_remove(range, "m")) %>%
    mutate(range = as.numeric(range)) %>%
    unnest(data) %>%
    select(Site, range, `_mean`)
}

## 1-2 Clean Data Functions ====
### Landscape Variable ====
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

# Function: Replacing vague site names
replace_site <- function(x) {
  x %>%
    mutate(Site = replace_values(Site,
                                 from = site_key$from,
                                 to = site_key$to
    ))
}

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

# Extract forest from land use areas 
get_forestarea <- function(x) {
  x %>%
    select(Site, range, processed) %>%
    unnest(processed) %>%
    filter(LandUseType == "Forest") %>%
    dplyr::rename(ForestArea = AreaProp)
}

# combining landscape variables together (land use and landsat)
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

### Individual Data ====
# Calculating flower estimates based on LM
combine_lm <- function(data, lm) {
  # selecting the model with lowest AICc
  model <- dredge(lm00) %>%
    as.data.frame() %>%
    slice_min(AICc, n=1) %>%
    select(-weight) %>%
    pivot_longer(cols= everything(),names_to = "coefficient", values_to = "Estimate")
  
  # Extract coefficients from lm
  coeff <- as.data.frame(summary(lm)$coefficients) %>%
    rownames_to_column(var = "coefficient") %>%
    select(coefficient) %>%
    left_join(model, by = "coefficient") %>%
    filter_out(is.na(Estimate))
  
  # Multiply measured traits by LM estimates
  data_lm <- data %>%
    mutate(
      across(any_of(coeff$coefficient), # check all the coefficients available in coeff
             function(x) {
               x * coeff$Estimate[match(cur_column(), coeff$coefficient)] # multiply values by coefficients estimates
             },
             .names = "{.col}_est"
      ) # regular naming expression "(colname)_est"
    )
  
  # Sum with intercept to get flower count
  data_est <- data_lm %>%
    mutate(estimate = coeff$Estimate[match("(Intercept)", coeff$coefficient)] +
             +rowSums(pick(ends_with("_est")), na.rm = TRUE))
  
  # Coalesce no. of flowers into one column (prioritising original flower count)
  data_est %>%
    mutate(mixed = round(coalesce(data_est$Flower, data_est$estimate)))
}

# combining plant traits together
plant_yield <- function(plant, seed, flowr) {
  herb <- plant_traits %>%
    mutate(HerbivRate = DmgLeaf / TotalLeaf)
  
  seed_data %>%
    select(PlantID, everything()) %>%
    full_join(inflo_sum, "PlantID") %>%
    mutate(SeedSet = Dev / mixed) %>%
    mutate(FertRate = (Dev + Undev) / mixed) %>%
    mutate(AvgMass = TotalDevMass / Dev) %>%
    full_join(herb, "PlantID")
}

# combining yield and landscape traits
yield_landscape <- function(plant, landscape, variety) {
  plant %>%
    group_by(Site) %>%
    nest() %>%
    left_join(landscape, by = "Site") %>%
    left_join(variety, by = "Site") %>%
    unnest(data)%>%
    mutate(PlantID = str_replace_all(PlantID, "-", "_"))
}
