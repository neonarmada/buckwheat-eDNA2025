p_load(ggplot2, tidyverse, ggsignif, rempsyc, piecewiseSEM, reformulas, DiagrammeR, vtree)

source("R/03_exploratory-analysis_functions.R")

buckwheat_eDNA <- read_csv("data/processed/eDNA_NMDS_scores.csv") %>%
  as.data.frame()
eDNA_species <- read_csv("data/processed/eDNA_sp_scores.csv")

buckwheat_trap <- read_csv("data/processed/trap_NMDS_scores.csv") %>%
  as.data.frame() %>%
  mutate(SiteHerbiv = 100*SiteHerbiv)


save_fig <- function(img_name, obj) {
  str_c("output/figs/", img_name, ".png") %>%
    ggsave(obj, width = 4800, height = 3200, units = "px", dpi = 500)
}

save_pSEM <- function(x, nm) {
  x %>%
    grVizToPNG(width = 5600, height = 3200, "output/figs", nm)
}

# ## Mature Seed Set x Variety Averages
# dev_avg <- buckwheat_eDNA %>% #Variety Mean for dev rate
#   select(Variety, DevRate) %>%
#   group_by(Variety) %>%
#   summarise(Avg = mean(DevRate)/100)
#
#
# ## Variety x DevRate Plot ====
# dev_var <- ggplot(data = buckwheat_eDNA, aes(x = Variety, y = DevRate/100)) +
#   geom_col(data = dev_avg, aes(x = Variety, y = Avg, fill = Variety), width = 0.3,
#            colour = "black", linewidth = .6) +
#   scale_fill_manual(values = c("Horominori" = "#9B287B", "Kitawase" = "#CC949D")) +
#   geom_point(size = 1) +
#   ## Remove gap between axis and plot
#   scale_y_continuous(expand = c(0,0)) +
#   geom_signif(comparisons = list(c("Horominori","Kitawase")), annotations = "*",
#               y_position = 0.085, textsize = 10, vjust = 0.5) +
#   coord_cartesian(ylim = c(0,0.095))+
#   labs(y = "Mature Seed Set") +
#   theme_classic(base_size=28) +
#   theme(legend.position = "none", axis.text.x = element_text(colour = "black"),
#         axis.text.y = element_text(colour = "black"))
# dev_var

## Herb_Variety Averages For Bar Plot ====
herb_avg <- buckwheat_eDNA %>% # Variety Mean for herb rate
  select(Variety, HerbivRate) %>%
  group_by(Variety) %>%
  summarise(Avg = mean(HerbivRate))

## Variety x Herbivory Plot
herbiv_graph <- ggplot(data = buckwheat_eDNA, aes(x = Variety, y = HerbivRate)) +
  geom_col(
    data = herb_avg, aes(x = Variety, y = Avg, fill = Variety), width = 0.3,
    colour = "black", linewidth = 1
  ) +
  scale_fill_manual(values = c("Horominori" = "#9B287B", "Kitawase" = "#CC949D")) +
  geom_point() +
  coord_cartesian(ylim = c(0, 115)) +
  ## Remove gap between axis and plot
  scale_y_continuous(expand = c(0, 0)) +
  geom_signif(
    comparisons = list(c("Horominori", "Kitawase")), annotations = "***",
    textsize = 10, vjust = 0.5, y_position = 105
  ) +
  labs(y = "Leaf Herbivory Rate") +
  theme_classic(base_size = 28) +
  theme(
    legend.position = "none", axis.text.x = element_text(colour = "black"),
    axis.text.y = element_text(colour = "black")
  )
herbiv_graph

## Site Yield x Forest Area Plot
# siteyield_plot <- ggplot(data = buckwheat_eDNA, aes(x = ForestArea, y = SiteYield)) +
#   geom_point() +
#   geom_smooth(method = "lm", formula = y ~ x, se = TRUE)
# siteyield_plot

## Site Yield vs Seed Set
# ggplot(data = buckwheat_eDNA, aes(x = ForestArea)) +
#   geom_col(aes(y = SiteYield)) +
#   geom_point(aes(y = DevRate * 2000)) +
#   scale_y_continuous(name = "SiteYield (Bar)",
#                      sec.axis = sec_axis(transform = ~./2000,
#                                          name = "DevRate (Scatter)")) +
#   theme_classic()

# eDNA =====
## NMDS Ordination =====



## eDNA Relationships ============
# Forest Area & NDVI to NMDS2
nice_scatter(
  data = buckwheat_eDNA,
  predictor = "ForestArea",
  response = "HerbivRate",
  has.confband = T,
  has.p = T
)

nice_scatter(
  data = buckwheat_eDNA,
  predictor = "NDVI",
  response = "HerbivRate",
  has.confband = T,
  has.p = T,
  colours = "green4"
)

# NMDS2 with DevRate and HerbivRate
nice_scatter(
  data = buckwheat_eDNA,
  predictor = "NMDS2",
  response = "DevRate",
  has.confband = T,
  has.p = T,
  colours = "orange2"
)

nice_scatter(
  data = buckwheat_eDNA,
  predictor = "NMDS2",
  response = "HerbivRate",
  has.confband = T,
  has.p = T,
  colours = "red3"
)

# Trap ====
# NMDS Ordnation
trap_nmds_plot <- ggplot(buckwheat_trap, aes(x = trap_NMDS1, y = trap_NMDS2)) +
  # Site Data (Circle)
  geom_point(shape = 21, size = 8, stroke = 1, aes(group = Site, fill = ForestArea)) +
  # colours
  scale_fill_viridis_c(direction = -1) +
  theme_bw(base_size = 28) +
  theme(
    axis.text = element_text(colour = "black"),
    axis.title = element_text(size = 24,colour = "black"), 
    legend.position = "right", legend.title = element_text(size = 16),
    legend.justification = "right", legend.text = element_text(size = 16),
    legend.background = element_rect(colour = "black"))
trap_nmds_plot


# Trap Relationships
nice_scatter(
  data = buckwheat_trap,
  predictor = "ForestArea",
  response = "NMDS2",
  has.confband = T,
  has.p = T
)

nice_scatter(
  data = buckwheat_trap,
  predictor = "NDVI_mean",
  response = "NMDS2",
  has.confband = T,
  has.p = T,
  colours = "green4"
)

nice_scatter(
  data = balk,
  predictor = "SiteYield",
  response = "DevRate",
  has.confband = T,
  has.p = T,
  colours = "red3"
)

edna <- buckwheat_eDNA %>%
  select(Site, DevRate) %>%
  group_by(Site) %>%
  nest()

balk <- buckwheat_trap %>%
  full_join(edna, by = "Site") %>%
  unnest(data)




# Abundance ====
abun <- read.csv("data/InsectSortingSheet_abun.csv")
abun_arr <- arrange(abun, desc(Abun_r)) %>%
  mutate(Taxon = factor(Taxon, levels = Taxon))
head(abun_arr)
rel_abun <- ggplot(data = abun_arr, aes(x = Taxon, y = Abun_r, fill = Order)) +
  geom_col(color = "black", position = "dodge", width = 1) +
  scale_fill_manual(values = c(
    "Diptera" = "#ab384a", "Hymenoptera" = "#91bcae",
    "Other" = "#b4c9e7"
  )) +
  labs(y = "Rel. Abundance") +
  ## remove gaps between plot and axis
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 0.18)) +
  theme_classic(base_size = 28) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, colour = "black"),
    axis.text.y = element_text(colour = "black"), legend.position = "inside",
    legend.justification = c("right", "top"), legend.text = element_text(size = 18),
    legend.background = element_rect(colour = "black")
  )
rel_abun

# Variable Partition Bars ====
vartpart <- read.csv("output/AOVTables/DevRate_AOV1.csv") %>%
  mutate(Factor = X) %>%
  select(Factor, everything(), -X)
head(vartpart)
vartpart_arr <- arrange(vartpart, Factor)
# Arrange Factors so that residue is on the bottom
vartpart_arr$Factor <- factor(
  vartpart_arr$Factor,
  levels = c("ForestArea", "Variety", "Morph", "HerbivRate", "Residue")
)

head(vartpart_arr)
# Stacked Elements plot (GreenPurplOrange)
vartpart_plot <- ggplot(data = vartpart_arr, aes(x = VarPar, y = percent, fill = Factor)) +
  geom_col(position = "fill", width = 0.25, colour = "black", linewidth = .55) +
  scale_fill_manual(values = c(
    "Residue" = "darkgrey", "Variety" = "#9B287B", "Morph" = "#63A8AF",
    "HerbivRate" = "#AEC6C4", "ForestArea" = "#FFC000"
  )) +
  theme_void() +
  theme(legend.position = "none")
vartpart_plot

# VarPar, v2
vartpart3 <- read.csv("output/VarPar_table4.csv")
vartpart_arr3 <- arrange(vartpart3, Factor)
vartpart_arr3$Factor <- factor(
  vartpart_arr3$Factor,
  levels = c(
    "ForestArea", "Variety", "Morph",
    "ForestAreaMorph", "ForestAreaVariety",
    "MorphVariety", "ForestAreaMorphVariety", "Residuals"
  )
)
view(vartpart_arr3)

# Stacked Elements plot (GreenPurplOrange)
vartpart_plot <- ggplot(data = vartpart_arr3, aes(x = VarPar, y = percent, fill = Factor)) +
  geom_col(position = "fill", width = 0.3, colour = "black", linewidth = .75) +
  scale_fill_manual(
    name = "Relative Contribution", breaks = c(
      "ForestArea", "Variety",
      "Morph", "GxE Interactions", "Residuals"
    ),
    values = c(
      "Residuals" = "grey", "Variety" = "#9B287B", "Morph" = "#63A8AF",
      "ForestArea" = "#FFC000", "GxE Interactions" = "#7F7F7F"
    ),
  ) +
  theme_void() +
  theme(legend.position = "none")
vartpart_plot


# ggsave ====
ggsave("figs/devrate_plot.png",
  plot = devrate_plot,
  width = 2400, height = 1600, units = "px", dpi = 300
)
ggsave("figs/seedset_plot.png",
  plot = seedset_plot,
  width = 2400, height = 1600, units = "px", dpi = 300
)
ggsave("figs/devvar_plot.png",
  plot = dev_var,
  width = 2400, height = 1600, units = "px", dpi = 300
)
ggsave("figs/herbiv_plot.png",
  plot = herbiv_graph,
  width = 2400, height = 1600, units = "px", dpi = 300
)
ggsave("figs/relabun_plot.png",
  plot = rel_abun,
  width = 2400, height = 1600, units = "px", dpi = 300
)
ggsave("figs/vartpart_plot.png",
  plot = vartpart_plot,
  width = 1200, height = 800, units = "px", dpi = 300
)
ggsave("figs/vartpart_plot2.png",
  plot = vartpart_plot,
  width = 1500, height = 1100, units = "px", dpi = 300
)

save_fig("eDNA_nmds.png", eDNA_nmds_plot)
save_fig("trap_nmds_clean.png", trap_nmds_plot)



save_pSEM(eDNA_SEM_plot(eDNA_fit), "eDNA_pSEM.png")
save_pSEM(trap_SEM_plot(trap_fit), "trap_pSEM.png")
