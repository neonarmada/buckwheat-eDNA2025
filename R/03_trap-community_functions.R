## 3-1 Load Data ====
trap_table <- read_csv("data/raw/InsectSortingSheet_v5.csv") %>%
  column_to_rownames(var = "Site")

# Import Sample Info
collected_data <- read_csv("data/processed/CollectedData_v11.csv")

## 3-2 Clean Data ====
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

## 3-3 Exploratory Analysis ====
trap_model <- function(trap) {
  psem(
    glm(SiteYield ~ trap_NMDS1 + trap_NMDS2 + SiteHerbiv + Variety, data = trap),
    glm(SiteHerbiv ~ trap_NMDS1 + trap_NMDS2 + ForestArea, data = trap),
    lm(trap_NMDS1 ~ ForestArea + Variety, data = trap),
    lm(trap_NMDS2 ~ ForestArea + Variety, data = trap),
    data = trap
  )
}

## 3-4 Data Visualisation ====
trap_SEM_plot <- function(SEM) {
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
    "trap_NMDS1",  2,  
    "trap_NMDS2",  2,  
    "SiteHerbiv",  3,
    "SiteYield",   4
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
