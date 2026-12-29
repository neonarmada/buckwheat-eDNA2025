# Library Call =====
p_load(tidyverse, tools)

# Function List =====
## 01. Landscape Analysis =======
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

## 01. Yield Data ====
variety_dat <- read_csv("data/raw/LocationData2024_v1.csv")

inflo_data <- read_csv("data/raw/inflodat2024_v1.csv")
plant_traits <- read_csv("data/raw/PlantTraits2024_v1.csv")
seed_data <- read_csv("data/raw/SeedData2024_v1.csv")
