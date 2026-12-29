p_load(ggplot2, tidyverse, vegan, phyloseq, lme4, MuMIn, styler, viridis, 
       piecewiseSEM, reformulas, DiagrammeR, microbiome, decontam, rempsyc)

# Import to Phyloseq ===========
set.seed(123)
source("R/02_clean-data_functions.R")

fun_otutab <- read_delim("data/processed/MicroCommunityData/fungi_unite_otutab.tsv") %>%
  clean_sampleID()
fun_taxtab <- read_delim("data/processed/MicroCommunityData/fungi_unite_taxtab.tsv") %>%
  column_to_rownames("ASVID") %>%
  as("matrix")
site_info <- read_delim("data/processed/landscape2025_v2.csv") %>%
  mutate(SowDate = as_date(SowDate))
fun_info <- fun_otutab %>%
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

fun_otu <- fun_otutab %>%
  select(-primer, -Site) %>%
  column_to_rownames("SampleID") %>%
  otu_table(taxa_are_rows = FALSE)
fun_tax <- fun_taxtab %>%
  tax_table()
fun_dat <- fun_info %>%
  sample_data()

fun_ps <- phyloseq(fun_otu, fun_tax, fun_dat)

fun_filt <- clean_phyloseq(fun_ps)

fun_adonis_otu <- otu_table(fun_filt) %>%
  data.frame()
fun_adonis_dat <- sample_data(fun_filt) %>%
  data.frame()

# ANOVA from community data matrix
fun_anova <- adonis2(fun_adonis_otu ~ ForestArea + SAVI + NDVI + EVI + SowDate, data = fun_adonis_dat, perm = 9999, by = "terms")
fun_anova

fun_nmds <- ordinate(fun_filt, "NMDS", "bray", autotransform = F)
plot(fun_nmds)
nmds_scrs <- scores(fun_nmds, display = c("sites")) %>%
  as.data.frame() %>%
  rownames_to_column(var = "SampleID")
fun_nmds_comb <- nmds_scrs %>%
  left_join(rownames_to_column(fun_info, "SampleID"), by = "SampleID" ) %>%
  rename(fun_NMDS1 = NMDS1) %>%
  rename(fun_NMDS2 = NMDS2)

sp_scrs <- scores(fun_nmds, display = c("species")) %>%
  as.data.frame() %>%
  rownames_to_column(var = "SampleID")

fun_nmds_plot <- ggplot(fun_nmds_comb, aes(x = fun_NMDS1, y = fun_NMDS2)) +
  geom_point(aes(fill = ForestArea), shape = 21, size = 3, stroke = 0.7) +
  # geom_polygon(aes(group = ForestArea, x = fun_NMDS1, y = fun_NMDS2, fill = ForestArea, colour = ForestArea), data = nmds_hull, alpha = 0.2) +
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
fun_nmds_plot