p_load(ggplot2, tidyverse, vegan, phyloseq, lme4, MuMIn, styler, viridis, 
       piecewiseSEM, reformulas, DiagrammeR, microbiome, decontam, rempsyc)

# Import to Phyloseq ===========
set.seed(123)

clean_sampleID <- function(x) {
  x %>%
  mutate(SampleID = str_remove(SampleID, "_P.[:graph:]+$")) %>%
    separate_wider_delim(SampleID, "_", names = c("primer", "SampleID"), too_many = "merge") %>%
    mutate(Site = str_remove(SampleID, "_[:graph:]+")) %>%
    mutate(Site = str_remove_all(Site, "[:digit:]")) %>%
    select(SampleID, Site, primer, everything())
}

bac_otu <- read_delim("data/processed/MicroCommunityData/bacteria_silva_otutab.tsv") %>%
  clean_sampleID()
bac_tax <- read_delim("data/processed/MicroCommunityData/bacteria_silva_taxtab.tsv") %>%
  column_to_rownames("ASVID") %>%
  as("matrix")
site_info <- read_delim("data/processed/landscape_2025.csv") %>%
  mutate(SowDate = as_date(SowDate))
bac_info <- bac_otu %>%
  select(SampleID, Site) %>%
  group_by(Site) %>%
  nest() %>%
  full_join(site_info, by = "Site") %>%
  unnest_longer(data) %>%
  mutate(SampleID = pull(data)) %>%
  select(-data) %>%
  column_to_rownames("SampleID") %>%
  mutate(TrueSample = case_when(
    Site == "Val" | Site == "NC"| Site == "EBlank" ~ "no",
    .default = "sample"
  ))

otu <- bac_otu %>%
  select(-primer, -Site) %>%
  column_to_rownames("SampleID") %>%
  otu_table(taxa_are_rows = FALSE)
tax <- bac_tax %>%
  tax_table()
dat <- bac_info %>%
  sample_data()

clean_phyloseq <- function(ps) {
  sample_data(ps)$neg <- sample_data(ps)$TrueSample == "no"
  contam <- isContaminant(ps, method="prevalence", neg="neg", threshold=0.5) %>%
    as.data.frame() %>%
    select(contaminant) %>%
    rownames_to_column("ASVID") %>%
    filter(contaminant == TRUE) %>%
    pull(ASVID) %>%
    as.vector()

  keep <- setdiff(sample_names(ps), contam)
  decontam <- prune_samples(keep, ps)
  
  
  y <- prune_samples(sample_sums(decontam) > 0, decontam)
  y1 <- prune_taxa(taxa_sums(y) > 0, y)
  y1 %>%
    subset_samples(Site != "EBlank") %>%
    subset_samples(Site != "Val") %>%
    subset_samples(Site != "NC")
}

bac_ps <- phyloseq(otu, tax, dat)

bac_filt <- clean_phyloseq(bac_ps)

bac_nmds <- ordinate(bac_filt, "NMDS", "bray", autotransform = F)
plot(bac_nmds)
bac_nmds_scrs <- scores(bac_nmds, display = c("sites")) %>%
  as.data.frame() %>%
  rownames_to_column(var = "SampleID") %>%
  rename(bac_NMDS1 = NMDS1) %>%
  rename(bac_NMDS2 = NMDS2)
bac_nmds_comb <- bac_nmds_scrs %>%
  left_join(rownames_to_column(bac_info, "SampleID"), by = "SampleID" )

sp_scrs <- scores(bac_nmds, display = c("species")) %>%
  as.data.frame() %>%
  rownames_to_column(var = "SampleID")

nmds_hull <- bac_nmds_comb %>%
  group_by(ForestArea) %>%
  slice(chull(bac_NMDS1, bac_NMDS2)) %>%
  ungroup()

## ANOVA/ANOSIM ========
bac_adonis_otu <- otu_table(bac_filt) %>%
  data.frame()
bac_adonis_dat <- sample_data(bac_filt) %>%
  data.frame()

# ANOVA from community data matrix
bac_anova <- adonis2(bac_adonis_otu ~ ForestArea, data = bac_adonis_dat, perm = 9999, by = "terms")
bac_anova

# bac_NMDS Plot
bac_nmds_plot <- ggplot(bac_nmds_comb, aes(x = bac_NMDS1, y = bac_NMDS2)) +
  geom_point(aes(fill = ForestArea), shape = 21, size = 3, stroke = 0.7) +
  # geom_polygon(aes(group = ForestArea, x = bac_NMDS1, y = bac_NMDS2, fill = ForestArea, colour = ForestArea), data = nmds_hull, alpha = 0.2) +
  scale_fill_viridis(direction = -1)+
  scale_colour_viridis(direction = -1)+
  theme_bw(base_size = 28) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(size = 24,colour = "black"), 
    legend.position = "none",
    legend.justification = c("right", "top"), legend.text = element_text(size = 18),
    legend.background = element_rect(colour = "black")
  )
bac_nmds_plot
