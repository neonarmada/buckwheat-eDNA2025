p_load(tidyverse, piecewiseSEM, reformulas, DiagrammeR)

# eDNA ====
## NMDS =====


## SEM =====
# Convert to dummy variables: Variety, Type, Morph
dummy_VTM <- function(x) {
  Kitawase <- ifelse(x$Variety == "Kitawase", 1, 0)
  Leaf <- ifelse(x$Type == "Leaf", 1, 0)
  Pin <- ifelse(x$Morph == "Pin", 1, 0)

  x %>%
    mutate(Kitawase = Kitawase) %>%
    mutate(Leaf = Leaf) %>%
    mutate(Pin = Pin)
}

# eDNA model specification
# eDNA_model <- function(x) {
#   psem(
#     lm(HerbivRate ~ ForestArea + NDVI + EVI + SAVI + eDNA_NMDS1 + eDNA_NMDS2, data = x),
#     lm(FertRate ~ HerbivRate + eDNA_NMDS1 + eDNA_NMDS2, data = x),
#     lm(SeedSet ~ Variety + HerbivRate + eDNA_NMDS1 + eDNA_NMDS2, data = x),
#     lm(eDNA_NMDS1 ~ ForestArea + NDVI + EVI + SAVI + Variety + Type + Morph, data = x),
#     lm(eDNA_NMDS2 ~ ForestArea + NDVI + EVI + SAVI + Variety + Type + Morph, data = x),
#     x
#   )
# }





cor_vars <- function(pSEM) {
  update(pSEM, ForestArea %~~% Variety)
}


