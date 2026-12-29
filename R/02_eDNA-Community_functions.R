## 2-1 Load Data Functions ====
# Import ASV Table
community_reads <- read_delim("data/raw/eDNA_flow/Neo2024_edna_community.tsv", delim = " ") %>%
  rename(Sample = query)

# Import Taxa Table
edna_taxon <- read_tsv("data/raw/eDNA_flow/taxonomy_qc_Neo2024_arthropod.tsv") %>%
  column_to_rownames(var = "query")

# Import Sample Info
collected_data <- read_csv("data/processed/CollectedData_v11.csv")

## 2-2 Clean Data Functions ====

# List of Contaminated Samples i.e. insect falling directly into the cup during eDNA collection
contaminated_samples <- c(
  "F_P02_L1", "F_P02_L2", "E_T03_L1", "E_T03_L2",
  "A_P01_L1", "A_P01_L2", "F_T02_L1", "F_T02_L2"
)

# Function to Trim Sample name
getSampleID <- function(x) {
  x %>%
    str_remove("^Neo_20250321_") %>%
    str_remove("_R1.fastq.gz$")
}

# Sets original sample ID as rownames
trimSampleID <- function(x) {
  x %>%
    mutate(TrimmedSamples = getSampleID(Sample)) %>%
    select(-Sample) %>%
    select(TrimmedSamples, everything()) %>% #<- making sample names first column
    column_to_rownames(var = "TrimmedSamples")
}

# Arthropods with identified class, removing human and fungi samples
arthroFilter <- function(x) {
  x %>%
    as("data.frame") %>% # Coerce into data frame to be accessed by filter f(x)
    filter(phylum == "Arthropoda" & class != "") %>%
    as("matrix") # Coerce into matrix to preserve row and col names in phyloseq
}

# getting some more sample details from name
get_eDNA_sampleID <- function(x) {
  plants <- x %>%
    rownames_to_column(var = "SampleID") %>%
    select(SampleID) %>%
    filter(!str_detect(SampleID, "Negative") & !str_detect(SampleID, "Blank")) %>%
    mutate(PlantID = str_extract(SampleID, "([:alnum:]{1,})_([:alnum:]{1,})")) %>% # get plant ID from eDNA sample ID
    mutate(Type = str_sub(SampleID, start = -2, end = -2)) # get eDNA collection target from sample ID
  
  replaced <- replace_values(plants$Type, "F" ~ "Flower", "L" ~ "Leaf") # replacing values to be more readable
  
  plants %>%
    mutate(Type = replaced) %>%
    group_by(PlantID) %>%
    nest()
}

add_blanks <- function(x, ID) {
  blanks <- ID %>%
    rownames_to_column(var = "SampleID") %>%
    select(SampleID) %>%
    filter(str_detect(SampleID, "Negative") | str_detect(SampleID, "Blank"))
  
  x %>%
    full_join(blanks, by = "SampleID")
}

clean_phyloseq <- function(x, contam) {
  keep <- setdiff(sample_names(x), contam)
  decontam <- prune_samples(keep, x)
  
  y <- prune_samples(sample_sums(decontam) > 10, decontam)
  y1 <- prune_taxa(taxa_sums(y) > 10, y)
  
  y1 %>%
    subset_samples(Site != "Blank")
}

## 2-3 Exploratory Analysis Functions ====
# Labels for species vectors
species_sort <- function(x) {
  y <- x %>%
    as.data.frame() %>%
    rownames_to_column(var = "ASVID") %>%
    select(ASVID, class, infraclass, order, family, genus, species)
  
  y_infraclass <- y %>%
    filter(is.na(order)) %>%
    group_by(infraclass) %>%
    mutate(label = str_c(infraclass, "_sp", row_number()))
  
  y_order <- y %>%
    filter_out(is.na(order)) %>%
    filter(is.na(family)) %>%
    group_by(order) %>%
    mutate(label = str_c(order, "_sp", row_number()))
  
  y_family <- y %>%
    filter_out(is.na(family)) %>%
    filter(is.na(genus)) %>%
    group_by(family) %>%
    mutate(label = str_c(order, "_", family, "_sp", row_number()))
  
  y_genus <- y %>%
    filter_out(is.na(genus)) %>%
    filter(is.na(species)) %>%
    group_by(genus) %>%
    mutate(label = str_c(order, "_", genus, "_sp", row_number()))
  
  y_species <- y %>%
    filter_out(is.na(species)) %>%
    group_by(species) %>%
    mutate(label = str_c(species, row_number()))
  
  bind_rows(y_infraclass, y_order, y_family, y_genus, y_species) %>%
    ungroup() %>%
    select(ASVID, label, order)
}

# pSEM model for eDNA
eDNA_model <- function(edna) {
  sem <- psem(
    lm(HerbivRate ~ ForestArea + eDNA_NMDS1 + eDNA_NMDS2, data = edna),
    lm(FertRate ~ HerbivRate + eDNA_NMDS1 + eDNA_NMDS2, data = edna),
    lm(SeedSet ~ Variety + HerbivRate + eDNA_NMDS1 + eDNA_NMDS2, data = edna),
    lm(eDNA_NMDS1 ~ ForestArea + Variety + Type + Morph, data = edna),
    lm(eDNA_NMDS2 ~ ForestArea + Variety + Type + Morph, data = edna),
    data = edna
  )
}

## 2-4 Data Visualisation Functions ====
# pSEM plot
eDNA_SEM_plot <- function(SEM) {
  coef <- coefs(SEM)
  
  # 1. Edge table
  edges <- coef %>%
    as.data.frame() %>%
    select(Response, Predictor, Estimate, P.Value) %>%
    filter(!str_detect(Predictor, "=")) %>%
    mutate(
      stars = case_when(
        P.Value < 0.001 ~ "***",
        P.Value < 0.01 ~ "**",
        P.Value < 0.05 ~ "*",
        TRUE ~ ""
      )) %>%
    mutate(est_num = suppressWarnings(as.numeric(Estimate))) %>%
    mutate(label = ifelse(
      is.na(est_num),
      str_c("p = ", round(P.Value, 3), stars),
      str_c(round(est_num, 3), stars)
    )) %>%
    mutate(color = case_when(
      P.Value >= 0.05 ~ "grey70",
      est_num > 0 ~ "RoyalBlue", # Handles categorical p < 0.05
      est_num < 0 ~ "Firebrick",
      is.na(est_num) ~ "black"
    )) %>%
    mutate(style = if_else(P.Value < 0.05, "solid", "dashed")) %>%
    mutate(penwidth = if_else(P.Value < 0.05, 2.0, 1.0)) %>%
    mutate(label = if_else(P.Value < 0.05, label, ""))
  
  # 2. Node table using your rank column (no x/y needed)
  nodes <- tribble(
    ~variable,        ~rank,
    "ForestArea",  1,
    "Variety",     1,
    "Type",        1,
    "Morph",       1,
    "eDNA_NMDS1",  2,  
    "eDNA_NMDS2",  2,  
    "HerbivRate",  3,
    "FertRate",    4,
    "SeedSet",     4
  ) %>%
    mutate(
      id = row_number(),
      shape = "rectangle",
      style = "filled",
      fillcolor = "white",
      fontcolor = "black"
    )
  
  # 3. Build graph with 'dot' layout and automatic spacing
  graph <- create_graph() %>%
    add_global_graph_attrs(attr = "layout", value = "dot", attr_type = "graph") %>%
    add_global_graph_attrs(attr = "rankdir", value = "TB", attr_type = "graph") %>%
    # add_global_graph_attrs(attr = "splines", value = "true", attr_type = "graph") %>%
    # add_global_graph_attrs(attr = "nodesep", value = "0.6", attr_type = "graph") %>%
    # add_global_graph_attrs(attr = "ranksep", value = "1.8", attr_type = "graph") %>%
    add_nodes_from_table(table = nodes, label_col = variable) %>%
    add_edges_from_table(
      table = edges,
      from_col = Predictor,
      to_col = Response,
      from_to_map = label
    )
  
  # 4. Automatically enforce your 'rank' groups in DOT syntax
  dot_code <- generate_dot(graph)
  
  rank_blocks <- nodes %>%
    group_by(rank) %>%
    summarise(block = paste0("{ rank = same; ", paste(id, collapse = "; "), "; }"), .groups = "drop") %>%
    pull(block) %>%
    paste(collapse = "\n")
  
  dot_code <- sub("}$", paste0("\n", rank_blocks, "\n}"), dot_code)
  
  # Render in grViz
  grViz(dot_code)
}