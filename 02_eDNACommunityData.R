# R Script v.13
# Library Call =====
p_load(ggplot2, tidyverse, vegan, phyloseq, lme4, MuMIn, styler, viridis, 
       piecewiseSEM, reformulas, DiagrammeR, microbiome, ComplexHeatMaps, microViz,
       vtree, ggsignif)

# Import to Phyloseq ===========
set.seed(123)
options(na.action = na.omit)

source("R/02_eDNA-Community_functions.R")

# Importing OTU Table
community_otu <- trimSampleID(community_reads)
otu <- otu_table(community_otu, taxa_are_rows = FALSE)

# Importing TAX Table
community_tax <- arthroFilter(edna_taxon)
tax <- tax_table(community_tax)

# Importing DAT Table
sample_IDs <- get_eDNA_sampleID(community_otu)
community_info <- sample_IDs %>%
  right_join(collected_data, by = "PlantID") %>%
  unnest(data) %>%
  add_blanks(community_otu) %>%
  column_to_rownames(var = "SampleID")

dat <- sample_data(community_info)

# Combine into phyloseq object
buckwheat_raw <- phyloseq(otu, tax, dat)
buckwheat_raw

# Phyloseq Pre-Processing
buckwheat_filtered <- clean_phyloseq(buckwheat_raw, contaminated_samples)

# Exploratory Analysis =====
## NMDS Ordination ======
nmds_filt <- ordinate(buckwheat_filtered, "NMDS", "bray", autotransform = F)
nmds_scrs <- scores(nmds_filt, display = c("sites")) %>%
  as.data.frame() %>%
  rownames_to_column(var = "SampleID")

dat2 <- community_info %>%
  rownames_to_column(var = "SampleID")
nmds_scrs_comb <- inner_join(nmds_scrs, dat2, by = "SampleID") %>%
  rename(eDNA_NMDS1 = NMDS1) %>%
  rename(eDNA_NMDS2 = NMDS2)


# Species Vectors
asv_labels <- community_tax %>%
  species_sort()

spscrs_labels <- nmds_filt %>%
  scores(display = c("species")) %>%
  as.data.frame() %>%
  rownames_to_column(var = "ASVID") %>%
  left_join(asv_labels, by = "ASVID") %>%
  rename(eDNA_NMDS1 = NMDS1) %>%
  rename(eDNA_NMDS2 = NMDS2)


## ANOVA/ANOSIM ========
adonis_otu <- otu_table(buckwheat_filtered) %>%
  data.frame()
adonis_dat <- sample_data(buckwheat_filtered) %>%
  data.frame()

# ANOVA from community data matrix
otu_anova <- adonis2(adonis_otu ~ ForestArea + Variety + Type + Morph, data = adonis_dat, perm = 9999, by = "terms")
otu_anova

# ANOSIM from community data matrix
# anosim(adonis_otu, adonis_dat$ForestArea, distance = "bray", perm = 9999)
# anosim(adonis_otu, adonis_dat$Type, distance = "bray", perm = 9999)
# anosim(adonis_otu, adonis_dat$Morph, distance = "bray", perm = 9999)
# anosim(adonis_otu, adonis_dat$Variety, distance = "bray", perm = 9999)

# Linear Model for NMDS1&2 (I dont know if this is correct or not)
lm(eDNA_NMDS1 ~ ForestArea + Variety + Type + Morph, data = nmds_scrs_comb) %>%
  anova()
lm(eDNA_NMDS2 ~ ForestArea + Variety + Type + Morph, data = nmds_scrs_comb) %>%
  anova() # eDNA_NMDS2 significantly influences ForestArea & Type

## Yield/Herbiv x Community ================
### FertRate Linear Model
fertrate_lm <- lm(FertRate ~ eDNA_NMDS1 + eDNA_NMDS2, data = nmds_scrs_comb)
summary(fertrate_lm)
fertrate_anova <- anova(fertrate_lm)
fertrate_anova

### SeedSet Linear Model
seedset_lm <- lm(SeedSet ~ Variety + eDNA_NMDS1 + eDNA_NMDS2, data = nmds_scrs_comb)
summary(seedset_lm)
seedset_anova <- anova(seedset_lm)
seedset_anova

### Herbiv Linear Model
herbiv_lm <- lm(HerbivRate ~ eDNA_NMDS1 + eDNA_NMDS2, data = nmds_scrs_comb)
summary(herbiv_lm)
herbiv_anova <- anova(herbiv_lm)
herbiv_anova

## Piecewise SEM ====
eDNA_fit <- nmds_scrs_comb %>%
  drop_na() %>%
  eDNA_model()

summary(eDNA_fit)

# Data Visualisation ====
## NMDS ggplot ====
# Convex Hull (adding the polygon shape to NMDS)
nmds_hull <- buckwheat_eDNA %>%
  group_by(Site) %>%
  slice(chull(eDNA_NMDS1, eDNA_NMDS2)) %>%
  ungroup()

# eDNA_NMDS Plot
eDNA_nmds_plot <- ggplot(buckwheat_eDNA, aes(x = eDNA_NMDS1, y = eDNA_NMDS2)) +
  # species vectors
  geom_segment(
    data = eDNA_species, aes(x = 0, xend = eDNA_NMDS1, y = 0, yend = eDNA_NMDS2),
    arrow = arrow(length = unit(0.25, "cm")), colour = "grey", alpha = 0.5
  ) +
  # species labels
  geom_text(data = eDNA_species, aes(x = eDNA_NMDS1, y = eDNA_NMDS2, label = label), size = 3.5, alpha = 0.2) +
  geom_point(aes(fill = ForestArea), shape = 21, size = 3, stroke = 0.7) +
  geom_polygon(aes(group = Site, x = eDNA_NMDS1, y = eDNA_NMDS2, fill = ForestArea, colour = ForestArea), data = nmds_hull, alpha = 0.2) +
  scale_fill_viridis_c(direction = -1) +
  scale_colour_viridis_c(direction = -1) +
  theme_bw(base_size = 28) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(size = 24,colour = "black"), 
    legend.position = "none",
    legend.justification = c("right", "top"), legend.text = element_text(size = 18),
    legend.background = element_rect(colour = "black")
  )
eDNA_nmds_plot

## pSEM Diagram =====
eDNA_SEM_plot(eDNA_fit)


# Data Output ====
save_fig <- function(img_name, obj) {
  str_c("output/figs/", img_name, ".png") %>%
    ggsave(obj, width = 4800, height = 3200, units = "px", dpi = 500)
}
save_pSEM <- function(x, nm) {
  x %>%
    grVizToPNG(width = 5600, height = 3200, "output/figs", nm)
}


write_csv(nmds_scrs_comb, "data/processed/eDNA_NMDS_scores.csv")
write_csv(spscrs_labels, "data/processed/eDNA_sp_scores.csv")