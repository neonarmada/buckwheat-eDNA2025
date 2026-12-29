---
title: "NeoNarmada_MastersThesis_Draftv1"
author:
  - name: "Neo Narmada"
    affiliation: "Graduate School of Environmental Sciences, Hokkaido University"
  - name: "Shunsuke Utsumi"
    affiliation: "Environmental Earth Science, Hokkaido University"
format:
  html:
    df-print: paged
    toc: true
    code-fold: true
knitr: true
execute:
  keep-md: true
abstract: |
  **add abstract here**
---
# Main Text

## Introduction

<!-- ### Benefits to using Flow eDNA: -->
<!-- - Non-invasive to insect community -->
<!-- - Non-invasive to crops -->
<!-- - can be used to detect visitors across time (not only present visitors) -->

## Methods

### Study Sites and Landscape analysis

The study was conducted in buckwheat fields in Horokanai, Japan (**add latitude longitude here**). Landscapes surrounding the study sites mainly comprised of deciduous mountainous forests, semi-natural landscape patches and agricultural fields (rice paddies, wheat, buckwheat). For buckwheat, the sowing season starts around (**month**), and harvested at around (**month**).

We estimated the surrounding natural habitat area using land use subdivision mesh data at a resolution of 100m (MLIT of Japan, 2021) and satellite imaging from HLS Sentinel-2 Multi-spectral Instrument Vegetation Indices Daily Global 30 m V2.0 (Neigh, 2025). In the QGIS 4.4 software (Quantum GIS Development Team, 2021), we measured the area of forest surrounding the estimated coordinates of the survey site at different radii (50m, 100m, 150m, 200m, 500m, 1500m, and 2000). For landsat imaging, soil-adjusted vegetation index (SAVI) and enhanced vegetation index (EVI) values greater than or equal to 0.35, and NDVI values greater than or equal to 0.5 are considered to be forests.


::: {.cell}
::: {.cell-output-display}
![Locations of buckwheat sites in 2025.](ThesisDraft_v1_files/figs/HorokanaiMap2025_v1.png){width=912}
:::
:::


**Note1: Add specific dates and timelines!**\
**Note2: Add landscape heterogeneity to the analysis (edge density)(?)**\
**Note3:  maybe need to add pesticide details(?)**\
**Note4: Do I need to add justification for what values i considered the baseline for forest(?)**

### Insect Community

#### Flow eDNA

Insect community surveys were conducted in Horokanai, Hokkaido, after buckwheat flowering, and before seed formation across six sites (SJ, SW, UN, SG, UB, TH; ) in July-August 2024. We selected three thrum and three pin individuals from each site (n=36) for insect sampling. All sampling equipment were sterilised with 1.0% sodium hypochlorite bleach solution. For each individual, we collected flower and leaf visitors separately. To collect flower visitor eDNA, we identified the inflorescences found on the buckwheat plant and sprayed a total of 250ml of RO water from a spray-bottle on the identified inflorescences across the individual, avoiding other parts of the plant. To collect leaf-visitor, we sprayed a total of 250ml of RO water across the leaves and stems of the buckwheat plant. Field-negative controls were created by spraying RO water into a sterilised cup directly, in the field. We collected the sprayed water in a sterilised cup. We used a syringe to filter 100ml of the collected water through a Sterivex filter cartridge, for two replications. We placed a plug at the outlet of the Sterivex filter, and added 2ml NAP buffer (Camacho-Sanchez et al., 2013) solution. The filter inlet was then closed, and cartridges were stored in a cool box before transferred to storage at -20°C. eDNA survey was conducted while wearing nitrile gloves, and was changed in between replications and individuals.

#### Traps

To sample site-wide insect visitors, we set up two flying interception traps at height of 1-2m located within 20m of the eDNA sampling points. The traps consisted of two crossed transparent acrylic panes above a collection chamber filled with water and a drop of detergent. Traps were set up in for two days (\~48h) each site. The insects were then collected and then identified down to Order level.

### Airborne Microbial eDNA Survey

To sample site-wide airborne microbial community, we conducted airborne eDNA collection across eight sites in July-September 2025. At each site, we collected at three different sampling points, starting at 2m from the farm edge, and at succeeding points 5m apart. The Coriolis Micro air sampler (Bertin Instruments, Montigny le Bretonneux, France) was set up at a height where the air inlet was positioned 20-30cm above the plant height, or where there are no plants, with the tripod fully extended (air inlet at 167cm above the ground). Air was collected in 15mL of MilliQ at a flow rate of 300L/min for 30 minutes at each sampling point, with collection fluid was topped back up to 15ml every 10 minutes. We affixed a sterile gauze was to the air sampler inlet with a rubber band to prevent insect from contaminating the collection fluid. We filtered the collection fluid into a Millex filter (**filter details here**) with a syringe. We placed a plug at the outlet of the Millex filter, and added 2ml NAP buffer (Camacho-Sanchez et al., 2013) solution. The filter inlet was then closed, and filters cartridges were stored in a cool box before transferred to storage at -20°C.

### Yield and Herbivory Rate Counting

We collected the same individuals from the flow eDNA survey from the farms just before harvest by cutting each plant at the base of the main stem. For every individual, we counted the number of mature seeds and undeveloped seeds, and measured the length and width of each infloresence. We then counted the number of withered flowers in a third of the inflorescences present in each individual. We used a linear model to estimate the total number of flowers per inflorescence, based on the width and length of inflorescences. Individual plant yield is calculated in two ways: fertilisation rate as the number of mature seeds and undeveloped seeds divided by the total number of flowers, and seed set the number of mature seeds divided by total number of flowers. We also calculated the leaf hearbivory rate for each individual as the number of leaves with herbivory damage divided by the total number of leaves.

### DNA Extraction

For each extraction cycle, an extraction blank sample was created by adding 2ml MilliQ in the place of RNALater solution. For flow eDNA samples, the RNALater solution in each Sterivex filter cartridge was removed by vacuum (EZ-Vac Vacuum Manifold) and then washed with 1 ml of MilliQ water twice. DNA was extracted from Sterivex cartridges using the DNeasy® Blood & Tissue Kit (QIAGEN, Hilden, Germany) referring to the method described by Minamoto et al. (2021). For airborne eDNA samples, the filters were extracted from the Millex cartridge by cutting the the cutting the cartridge open with a scalpel heated under a bunsen burner. Extracted filters were placed in a microtube with 400μL PBS buffer and five autoclaved steel balls. The filter was ground in the TissueLyser II (Qiagen) at 30Hz for 4 minutes. 220μL of ProK-AL mixture was added to each sample, and incubated at 56%deg;C for 30 minutes. The supernatant was then purified using the DNeasy® Blood & Tissue Kit (QIAGEN, Hilden, Germany) referring to the method described by Minamoto et al. (2021).

### Library Preparation and Sequencing

**Note: maybe I have to write the sequences of the primers.**\
Four negative controls (PCR-negative controls) were used to monitor contamination during the experiments. For the first PCR, 6 μL KAPA HiFi HotStart ReadyMix (KAPA Biosystems, Wilmington, WA, USA), 1.4 μL primer (5 μM of each primer; Forward, mlCOIIntF; Reverse, HCO219837) with adaptor and six random bases, 1.2 μL MilliQ Water, and 2 μL of extracted template DNA. After an initial 2 min denaturation at 95°C, the samples were cycled in the following thermal profile: denaturation at 98°C for 20s, annealing at 52°C for 30s, and extension at 72°C for 30s, with a final extension at 72°C for 5 min (50 cycles). The first PCR product was then purified using AMPure XP beads (PCR product: AMPure XP beads = 1:1.8; Beckman Coulter, Brea, California, USA).

2nd PCR was performed with 30 μl reaction volume containing 15 μl of 2 × PCR buffer for KOD Fx Neo, 1.7 μl of each primer, 6.0 μl of 2mM dNTPs, 0.6 μl of KOD Fx Neo Polymerase, and 5.0 μl of purified 1st PCR products. After an initial 2 min denaturation at 95°C, the samples were cycled in the following thermal profile: denaturation at 98°C for 10s, annealing at 60°C for 30s, and extension at 68°C for 30s, with a final extension at 68°C for 5 min (20 cycles).

To prepare for the sequencing of PCR products, 100ng of each second PCR product was pooled together. The pooled library was size-selected using Gel Extraction at 400-600bp. The double-stranded DNA concentration of the library was quantified using a Qubit dsDNA HS assay kit and Qubit fluorometer (Thermo Fisher Scientific, Waltham, MA, USA), and confirmed with KAPA SYBR FAST qPCR kit. The double-stranded DNA concentration of the library was adjusted to 4 nM using Milli-Q water, and the DNA was applied to the MiSeq platform (Illumina, San Diego, CA, USA). Sequencing was performed using a MiSeq Reagent Kit v3 for 600 cycles PE (Illumina, San Diego, CA, USA).

### Sequence Data Processing and Statistical Analysis

All analyses were performed using the R software. We constructed models at each distance (50m, 100m, 150m, 200m, 500m, 1500m, and 2000) and selected the model which best explains the total insect abundance caught by traps. The model that had the lowest AICc value (1000m) was used in subsequent analyses.

The raw Miseq data was first converted into the FASTQ file format using the bcl2fastq program provided by Illumina. FASTQ files are then analysed via the DADA2 pipeline (<https://benjjneb.github.io/dada2/>). Sequencing results were processed, and imported into the phyloseq package. Sample data contribution to change insect visitors was measures with the vegan package. All the code for data analysis is available here: <https://github.com/neonarmada/Buckwheat2024_eDNA>.

**Note1: also do the radius model selection for airborne microbes bcs they might be a different area**

## Results

### Landscape Range
Using SAVI over land use mesh because higher resolution and more recent data. Using SAVI over other indices because clearer contrast between forest and non-forest compared to NDVI (about the same as EVI)

::: {.cell}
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



### Sequencing Results

After demultiplexing and primer sorting, the sequencing yielded 19,589 reads.

### Detected Species

We detected a total of 139 taxa. Out of 139, 48 were fungi, 41 ascomycota and 7 basidiomycota. These reads were removed from analysis. The six chordata asvs were also removed from analysis. 31 asvs were from class insecta. 6 insect orders were represented in the data: Coleoptera, Diptera, Hemiptera, Lepidoptera, Psocoptera, and Thysanoptera. Mites from the class Arachnida were also detected, namely ***Aceria tosichella***. We also excluded four other ASVs due to (smth). {cite the paper that remove asvs}

### Factors affecting visitors

Environment, flower/leaf, morph and genetic variety. All except morph significantly changes insect visitors.\
Pasted image 20250617105105.png

### yield x community

NMDS2 is negatively related to yield !!!

## Discussion

### Take-home Message

1.  

2.  We can use eDNA to directly relate yield with insect community (emphasize non-invasive).

3.  

4.  Forest area, collection location and genetic variety of plant changes insect community

5.  

# References

1.  (Yoneya et al. 2023)
2.  (Thomsen and Sigsgaard 2019)
3.  (Newton et al. 2023)
4.  (Allen et al. 2021)
