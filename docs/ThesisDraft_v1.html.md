---
title: "Landscape-driven shifts in insect and airborne microbial communities and their consequences for reproductive success in self-incompatible buckwheat: an environmental DNA approach"
author:
  - name: "Neo Narmada"
    affiliation: "Graduate School of Environmental Sciences, Hokkaido University"
  - name: "Shunsuke Utsumi"
    affiliation: "Environmental Earth Science, Hokkaido University"
format:
  # pdf:
  #   toc: true
  #   colorlinks: true
  #   papersize: A4
  #   mainfont: "Times New Roman"
  html:
    df-print: paged
    toc: true
    code-fold: true
    mainfont: "Calibri"
knitr: true
execute:
  keep-md: true
abstract: |
  **add abstract here**
bibliography: "ThesisDraft_v1_files/citation-test.bib"
csl: "ThesisDraft_v1_files/journal-of-ecology.csl"
---

# Main Text

## Introduction

<!-- ### Benefits to using Flow eDNA: -->

<!-- - Non-invasive to insect community -->

<!-- - Non-invasive to crops -->

<!-- - can be used to detect visitors across time (not only present visitors) -->

In this study, we utilised recent advancements in terrestrial eDNA metabarcoding techniques to investigate these three questions: (1) how much do the surrounding landscape affect reproductive success of crops in a farm via insect visitors, (2) what other taxonomic groups are influenced by this farm-landscape relationship, and (3) how do different spatial scales influence the relationship between farm and landscape. Using non-invasive eDNA sampling methods, we show whether changes in crop health and reproductive success in different sites can be attributed to insect visitor and airborne microbial communities.

## Material and Methods

### Study Sites and Landscape analysis

**Note1: use OSM as landuse data [@gelmi-candussoLeveragingOpenSourceGeographic2024]**\
**Note2: Add landscape heterogeneity to the analysis (edge density) [@weissTraitfilteredResponsesMammal2026]**\
**Note3: maybe need to add pesticide details(?)**\
**Note4: Do I need to add justification for what values i considered the baseline for forest(?)**

The study was conducted in buckwheat fields in Horokanai, Japan (44&deg;1'N, 142&deg;9'E). Landscapes surrounding the study sites mainly comprised of deciduous mountainous forests, semi-natural landscape patches and agricultural fields (rice paddies, wheat, buckwheat). The fields we conducted our study in contained one of these four crops: Kitawase buckwheat (*Fagopyrum esculentum var. Kitawase*), Horominori buckwheat (*Fagopyrum esculentum var. Horominori*), Kitahonami wheat (*Triticum aestivum var. Kitahonami*), or corn (*Zea mays*). For buckwheat sites, the buckwheat sowing season starts in the middle of June, and harvested at the end of August.

We estimated the surrounding natural habitat area using land use subdivision mesh data at a resolution of 100m [@mlit-land-use-mesh-dataset] and satellite imaging from HLS Sentinel-2 Multi-spectral Instrument Vegetation Indices Daily Global 30 m V2.0 [@neighHLSSentinel2Multispectral2025]. In the QGIS 4.4 software [@nyalldawsonQgisQGIS4402026], we measured the area of forest surrounding the estimated coordinates of the survey site at different radii (50m, 100m, 150m, 200m, 500m, 1500m, and 2000). For landsat imaging, soil-adjusted vegetation index (SAVI) and enhanced vegetation index (EVI) values greater than or equal to 0.35, and NDVI values greater than or equal to 0.5 are considered to be forests.


::: {.cell}
::: {.cell-output-display}
![Locations of buckwheat sites in 2025.](ThesisDraft_v1_files/figs/Map2025_v2.png){#fig-sites-2025 width=1368}
:::
:::


### Insect Community

#### Flow eDNA

Insect community surveys were conducted after buckwheat flowering, and before seed formation across six sites (SJ, SW, UN, SG, UB, TH; @fig-sites-2025) in July-August 2024. We selected three thrum and three pin individuals from each site (n=36) for insect sampling. All sampling equipment were sterilised with 1.0% sodium hypochlorite bleach solution. For each individual, we collected flower and leaf visitors separately. To collect flower visitor eDNA, we identified the inflorescences found on the buckwheat plant and sprayed a total of 250ml of RO water from a spray-bottle on the identified inflorescences across the individual, avoiding other parts of the plant. To collect leaf-visitor, we sprayed a total of 250ml of RO water across the leaves and stems of the buckwheat plant. Field-negative controls were created by spraying RO water into a sterilised cup directly, in the field. We collected the sprayed water in a sterilised cup. We used a syringe to filter 100ml of the collected water through a Sterivex filter cartridge, for two replications. We placed a plug at the outlet of the Sterivex filter, and added 2ml NAP buffer solution [@camacho-sanchezPreservationRNADNA2013]. The filter inlet was then closed, and cartridges were stored in a cool box before transferred to storage at -20&deg;C. eDNA survey was conducted while wearing nitrile gloves, and was changed in between replications and individuals.

#### Insect Traps

To sample site-wide insect visitors, we set up two flying interception traps at height of 1-2m located within 20m of the eDNA sampling points. The traps consisted of two crossed transparent acrylic panes above a collection chamber filled with water and a drop of detergent. Traps were set up in for two days (\~48h) each site. The insects were then collected and then identified down to order level.

### Airborne Microbial eDNA Survey

To sample site-wide airborne microbial community, we conducted airborne eDNA collection across nine sites in July-September 2025. At each site, we collected at three different sampling points, starting at 2m from the farm edge, and at succeeding points 5m apart. The Coriolis Micro air sampler (Bertin Instruments, Montigny le Bretonneux, France) was set up at a height where the air inlet was positioned 20-30cm above the plant height, or where there are no plants, with the tripod fully extended (air inlet at 167cm above the ground). Air was collected in 15mL of MilliQ PCR grade water at a flow rate of 300L/min for 30 minutes at each sampling point, with collection fluid was topped back up to 15ml every 10 minutes. We affixed a sterile gauze was to the air sampler inlet with a rubber band to prevent insect from contaminating the collection fluid. We filtered the collection fluid into a Millex&trade;-GV filter (.22&micro;m PVDF; Merck, Darmstadt, Germany) with a syringe. We placed a plug at the outlet of the Millex filter, and added 2ml NAP buffer solution. The filter inlet was then closed, and filters cartridges were stored in a cool box before transferred to storage at -20&deg;C.

### Yield and Herbivory Rate Counting

We collected the same individuals from the flow eDNA survey from the farms just before harvest by cutting each plant at the base of the main stem. For every individual, we counted the number of mature seeds and undeveloped seeds, and measured the length and width of each infloresence. We then counted the number of withered flowers in a third of the inflorescences present in each individual. We used a linear model to estimate the total number of flowers per inflorescence, based on the width and length of inflorescences. Individual plant yield is calculated in two ways: fertilisation rate as the number of mature seeds and undeveloped seeds divided by the total number of flowers, and seed set the number of mature seeds divided by total number of flowers. We also calculated the leaf hearbivory rate for each individual as the number of leaves with herbivory damage divided by the total number of leaves.

### DNA Extraction

**Note: maybe combine DNA extraction and library prep parts.**

For flow eDNA samples, the RNALater solution in each Sterivex filter cartridge was removed by vacuum (EZ-Vac Vacuum Manifold) and then washed with 1 ml of MilliQ water twice. DNA was extracted from Sterivex cartridges using the DNeasy® Blood & Tissue Kit (QIAGEN, Hilden, Germany) referring to the method described by @minamotoIllustratedManualEnvironmental2021. For each extraction cycle, an extraction blank sample was created by adding 2ml MilliQ in the place of RNALater solution.

For airborne eDNA samples, the filters were extracted from the Millex cartridge by cutting the the cutting the cartridge open with a scalpel heated under a bunsen burner. Extracted filters were placed in a microtube with 400&micro;L PBS buffer and five autoclaved steel balls. The filter was ground in the TissueLyser II (Qiagen) at 30Hz for 4 minutes. Digestion was conducted by adding 220&micro;L of Proteinase K-AL mixture to each sample, and incubating at 56&deg;C for 30 minutes. The supernatant was then purified using the DNeasy® Blood & Tissue Kit (QIAGEN, Hilden, Germany) referring to the same method described above. Extraction blanks were created by inserting a clean Millex filter instead of the sample filter.

### Library Preparation and Sequencing

**Note: maybe I have to write the sequences of the primers.**\
For flow eDNA samples, PCR was conducted using 6 &micro;L KAPA HiFi HotStart ReadyMix (KAPA Biosystems, Wilmington, WA, USA), 1.4 &micro;L 5&micro;M primer (Forward, mlCOIIntF; Reverse, HCO219837), 1.2 &micro;L MilliQ Water, and 2 &micro;L of extracted template DNA for a final volume of 20&deg;L. After an initial 2 min denaturation step at 95&deg;C, the samples were cycled in the following thermal profile: 50 cycles of denaturation at 98&deg;C for 20s, annealing at 52&deg;C for 30s, and extension at 72&deg;C for 30s followed by a final extension step at 72&deg;C for 5 min. We made eight PCR replicates and pooled them together after amplification for each extraction sample. The combined PCR products were then purified using AMPure XP beads (PCR product : AMPure XP beads = 1:1.8; Beckman Coulter, Brea, California, USA). Four negative controls (PCR-negative controls) were used to monitor contamination during the experiments. Index primer attachment was performed with 30 &micro;l reaction volume containing 15&micro;l of 2 × PCR buffer for KOD Fx Neo, 1.7&micro;l of each primer, 6.0&micro;l of 2mM dNTPs, 0.6&micro;l of KOD Fx Neo Polymerase, and 5.0&micro;l of purified PCR products. After an initial 2 min denaturation step at 94&deg;C, the samples were cycled in the following thermal profile: 20 cycles of denaturation at 98&deg;C for 10s, annealing at 60&deg;C for 30s, and extension at 68&deg;C for 30s, followed by a final extension at 68&deg;C for 5 min. 100ng of each second PCR product was pooled together and size-selected using Gel Extraction at 400-600bp. The double-stranded DNA concentration of the library was quantified using a Qubit fluorometer (Thermo Fisher Scientific, Waltham, MA, USA), and confirmed with the KAPA SYBR FAST qPCR kit (StepOnePlus&trade; Real-Time PCR System, Thermo Fisher Scientific, Waltham, USA). The double-stranded DNA concentration of the library was adjusted to 4 nM using MilliQ, and the DNA was applied to the MiSeq platform (Illumina, San Diego, CA, USA). Sequencing was performed in-house using a MiSeq Reagent Kit v3 for 600 cycles PE (Illumina, San Diego, CA, USA). 

For the airborne eDNA samples, amplification was conducted using 0.2&micro;L KOD FX Neo, 2.0&micro;L 2mM dNTPs, 5.0&micro;L 2x PCR buffer for KOD FX Neo, 0.2&micro;L forward primer, 0.2&micro;L reverse primer, 1.4&micro;L MilliQ and 1.0 &micro;L extracted template DNA for a total volume of 10&micro;L. Amplification of fungi (ITS KYO1; ITS KYO2), and bacteria (16S 515F; 16S 806R) samples were conducted separately. The fungi samples were cycled in the following conditions: 2min initial denaturation at 94&deg;C followed by 50 cycles of denaturation at 94&deg;C for 15s, annealing at 50&deg;C for 30s, and extension at 68&deg;C for 90s followed by a final extension step at 68&deg;C for 7 min. The bacteria samples were cycled in the following conditions: 2min initial denaturation at 94&deg;C followed by 40 cycles of denaturation at 98&deg;C for 10s, annealing at 50&deg;C for 30s, and extension at 68&deg;C for 30s followed by a final extension step at 68&deg;C for 7min. Four PCR replicates were made and pooled after amplification for each extraction sample. The combined PCR products were then purified using KAPA HyperPure beads (PCR product : beads = 1:0.9; Nippon Gene, Tokyo, Japan). Index primer attachment was performed with 0.32&micro;L KOD FX Neo, 3.2&micro;L dNTPs, 8&micro;L 2x PCR buffer for KOD FX Neo, 1&micro;L Forward index primer, 1&micro;L Reverse index primer, 0.48&micro; MilliQ and 2&micro;L of purified PCR products. Cycling conditions of index primer attachment, and subsequent library preparation steps are identical to the steps taken in the flow eDNA library preparation. The finished library was sent to Macrogen Japan for sequencing.

### Sequence Data Processing and Statistical Analysis

**Note1: also do the radius model selection for airborne microbes bcs they occur at a different spatial range.**

All analyses were performed using the R software [@R-software]. We constructed models at each distance (50m, 100m, 150m, 200m, 500m, 1500m, and 2000) and selected the model which best explains the total insect abundance caught by traps. The model that had the lowest AICc value (1000m) was used in subsequent analyses.

The raw Miseq data was first converted into the FASTQ file format using the bcl2fastq program provided by Illumina. FASTQ files are then analysed via the DADA2 pipeline [@callahanDADA2HighresolutionSample2016]. Sequencing results were processed, and imported into the phyloseq package. All the code for data analysis is available here: <https://github.com/neonarmada/Buckwheat2024_eDNA>.

## Results

### Landscape Range

Using SAVI over land use mesh because higher resolution and more recent data. Using SAVI over other indices because clearer contrast between forest and non-forest compared to NDVI (about the same as EVI) See @tbl-landscape-radius.


::: {#tbl-landscape-radius .cell tbl-cap='Results of model selection of which landscape radius around the site best explains the abundance of insects collected in flying-interception traps.'}
::: {.cell-output-display}
`````{=html}
<div data-pagedtable="false">
  <script data-pagedtable-source type="application/json">
{"columns":[{"label":["ranges"],"name":[1],"type":["chr"],"align":["left"]},{"label":["Intercept"],"name":[2],"type":["dbl"],"align":["right"]},{"label":["SAVI"],"name":[3],"type":["dbl"],"align":["right"]},{"label":["df"],"name":[4],"type":["int"],"align":["right"]},{"label":["logLik"],"name":[5],"type":["dbl"],"align":["right"]},{"label":["AICc"],"name":[6],"type":["dbl"],"align":["right"]},{"label":["delta"],"name":[7],"type":["dbl"],"align":["right"]},{"label":["weight"],"name":[8],"type":["dbl"],"align":["right"]}],"data":[{"1":"range_500","2":"-55.376810","3":"536.8893","4":"3","5":"-32.08250","6":"82.16500","7":"0.000000","8":"0.50128313"},{"1":"range_50","2":"73.005236","3":"292.9005","4":"3","5":"-33.48257","6":"84.96515","7":"2.800144","8":"0.12360597"},{"1":"range_100","2":"63.053123","3":"305.5133","4":"3","5":"-33.86788","6":"85.73577","7":"3.570764","8":"0.08408173"},{"1":"range_150","2":"61.047915","3":"316.8963","4":"3","5":"-33.89213","6":"85.78425","7":"3.619247","8":"0.08206796"},{"1":"range_1000","2":"4.586784","3":"314.4862","4":"3","5":"-34.02555","6":"86.05110","7":"3.886100","8":"0.07181700"},{"1":"range_2000","2":"-9.508068","3":"304.9058","4":"3","5":"-34.33380","6":"86.66760","7":"4.502595","8":"0.05276634"},{"1":"range_1500","2":"22.598634","3":"242.6695","4":"3","5":"-34.48323","6":"86.96646","7":"4.801452","8":"0.04544237"},{"1":"range_200","2":"68.011995","3":"266.8147","4":"3","5":"-34.63777","6":"87.27553","7":"5.110529","8":"0.03893550"}],"options":{"columns":{"min":{},"max":[10]},"rows":{"min":[10],"max":[10]},"pages":{}}}
  </script>
</div>
`````
:::
:::





## Discussion

### Take-home Message

1.  

2.  We can use eDNA to directly relate yield with insect community (emphasize non-invasive).

3.  

4.  Forest area, collection location and genetic variety of plant changes insect community

5.  

# References
::: {#refs}
:::