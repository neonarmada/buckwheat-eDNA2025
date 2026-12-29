p_load(ggplot2, tidyverse, vegan, phyloseq, lme4, MuMIn, styler, viridis, 
       piecewiseSEM, reformulas, DiagrammeR, microbiome,
       vtree, ggsignif)
set.seed(123)

## Importing Data & Prep
source("R/03_trap-community_functions.R")

## 3-2 Clean Data ====
trap_insects <- trap_table %>%
  mutate(Hemiptera = Homoptera + Hemiptera + Aphid) %>%
  select(-Homoptera, -Aphid) %>%
  rownames_to_column("TrapID") %>%
  mutate(Site = str_sub(TrapID, start = 1, end = 1)) %>%
  mutate(Colour = str_sub(TrapID, start = -1, end = -1)) %>%
  replace_site() %>%
  unite(Site, Colour, col = "TrapID", sep = "_") %>%
  select(TrapID, everything()) %>%
  column_to_rownames("TrapID")

## NMDS scores
dist <- vegdist(trap_insects, method = "bray")
nmds <- metaMDS(trap_insects, autotransform = F)
plot(nmds)
nmds_result <- as.data.frame(scores(nmds, display = c("site"))) %>%
  rename(trap_NMDS1 = NMDS1) %>%
  rename(trap_NMDS2 = NMDS2)


# shannon <- insect %>%
#   diversity("shannon") %>%
#   as.data.frame() %>%
#   rename(div = ".") %>%
#   rownames_to_column(var = "TrapID")


site_data <- collected_data %>%
  select(Site, Variety, ForestArea, SiteYield, HerbivRate) %>%
  drop_na() %>%
  group_by(Site) %>%
  mutate(SiteHerbiv = mean(HerbivRate)) %>%
  distinct(ForestArea, .keep_all = T) %>%
  select(-HerbivRate) %>%
  ungroup()

trap_nmds_comb <- nmds_result %>%
  rownames_to_column(var = "TrapID") %>%
  separate_wider_delim(TrapID, "_", names = c("Site", "Colour")) %>%
  group_by(Site) %>%
  nest() %>%
  left_join(site_data, by = "Site") %>%
  unnest(data) %>%
  as.data.frame()

## 3-3 Exploratory Analysis ====
lm_NMDS1 <- lm(trap_NMDS1 ~ ForestArea, data = trap_nmds_comb)
summary(lm_NMDS1)
anova(lm_NMDS1)

lm_NMDS2 <- lm(trap_NMDS2 ~ ForestArea, data = trap_nmds_comb)
summary(lm_NMDS2)
anova(lm_NMDS2)

### pSEM ====
trap_fit <- trap_nmds_comb %>%
  trap_model()
summary(trap_fit)

## 3-4 Data Visualisation ====
trap_SEM_plot(trap_fit)
