# Prep ====
p_load(ShortRead, tidyverse, dada2, Biostrings, DECIPHER, phyloseq)
# Divided fungal and bacteria FASTQ files
source("R/00_sequence-processing_functions.R")

# Bacteria =====
## 1. Checking reads using ShortRead ====
check_fastq("data/raw/HN00293373/BacteriaReads/", 61)

## 2. Read Quality Check, using "fastp" program () ====
# tried with MiniConda: failed. 
#
# In WSL (Windows Subsystem for Linux) Environment:
# $ wget https://repo.continuum.io/archive/Anaconda3-2026.07-1-Linux-x86_64.sh
# $ bash Anaconda3-2026.07-1-Linux-x86_64.sh
# 
# close and reopen WSL
# $ conda
# $ conda install -c bioconda fastp
# $ fastp
# $ cd (fastq file path)
# $ ls *.fastq.gz | sed 's/_[12]\.fastq\.gz//g' | sort -u > FastQ_list.txt
# $ mkdir trimmed
# $ mkdir trimmed_QC
# $ for file in `cat FastQ_list.txt` ;do fastp --detect_adapter_for_pe -i ${file}_1.fastq.gz -I ${file}_2.fastq.gz -o ./trimmed/${file}_P.forward.fastq.gz -O ./trimmed/${file}_P.reverse.fastq.gz -h ./trimmed_QC/${file}_report.html -j ./trimmed_QC/${file}_report.json -w 16;done
# $ fastqc (OPTIONAL)

## 3. Read Processing for community matrix ====
bacTrim_path <- "data/raw/HN00293373/BacteriaReads/trimmed/"
bac_FNs_F <- bacTrim_path %>%
  list.files(pattern = "P\\.forward\\.fastq\\.gz$", full.names = TRUE) %>%
  sort()
bac_FNs_R <- bacTrim_path %>%
  list.files(pattern = "P\\.reverse\\.fastq\\.gz$", full.names = TRUE) %>%
  sort()
bac_sample_names <- bac_FNs_F %>%
  basename() %>%
  map(str_remove, "_P.([:alpha:]+)\\.fastq\\.gz$")

## Inspecting read quality
plotQualityProfile(bac_FNs_F[61:64])
plotQualityProfile(bac_FNs_R[61:64])

fwd_16S <- "GTGCCAGCMGCCGCGGTAA"  #16S V4 515F
rev_16S <- "GGACTACHVGGGTWTCTAAT"  #16S V4 806R

fwd_16S_orients <- allOrients(fwd_16S)
rev_16S_orients <- allOrients(rev_16S)
orients_16S <- c(fwd = fwd_16S_orients, rev = rev_16S_orients) %>%
  as.data.frame()

primer_hits(bac_FNs_F, bac_FNs_R, orients_16S, 61)

## Removing adapter sequences from sequencing reads w/ cutadapt
## file from (https://github.com/marcelm/cutadapt/releases)
## I downloaded cutadapt.exe v4.0 in GitHub and put into root dir. Include cutadapt in .gitignore
cutadapt <- "cutadapt.exe"
system2(cutadapt, args = "--version")

### Making file path for cutadapt output
bacCut_path <- "data/raw/HN00293373/BacteriaReads/cutadapt"
if(!dir.exists(bacCut_path)) dir.create(bacCut_path)
### File outputs for cutadapt
bacCut_output_F <- file.path(bacCut_path, basename(bac_FNs_F))
bacCut_output_R <- file.path(bacCut_path, basename(bac_FNs_R))

### RevComp of 16S Primer
fwd_16S_rc <- fwd_16S %>%
  dada2::rc()
rev_16S_rc <- rev_16S %>%
  dada2::rc()
fwd_16S_cut <- paste("-g", fwd_16S, "-a", rev_16S_rc, sep = " ")
rev_16S_cut <- paste("-g", rev_16S, "-a", fwd_16S_rc, sep = " ")

### Run Cutadapt
for(i in seq_along(bac_FNs_F)) {
  system2(cutadapt, args = c(
    fwd_16S_cut, rev_16S_cut, "-n", 2, # -n 2 required to remove FWD and REV from reads
    "-o", bacCut_output_F[i], "-p", bacCut_output_R[i], # output files
    bac_FNs_F[i], bac_FNs_R[i])) # input files
}

### Checking cutadapt output
#### Bac_HSO1_B1 Fwd Read
check_fastq("data/raw/HN00293373/BacteriaReads/", 61)
check_fastq("data/raw/HN00293373/BacteriaReads/cutadapt/", 61)
#### Bac_HSO1_B1 Rev Read
check_fastq("data/raw/HN00293373/BacteriaReads/", 62)
check_fastq("data/raw/HN00293373/BacteriaReads/cutadapt/", 62)

# Filenames for cutadapt outputs
bacCut_FNs_F <- bacCut_path %>%
  list.files(pattern = "P\\.forward\\.fastq\\.gz$", full.names = TRUE) %>%
  sort()
bacCut_FNs_R <- bacCut_path %>%
  list.files(pattern = "P\\.reverse\\.fastq\\.gz$", full.names = TRUE) %>%
  sort()
primer_hits(bacCut_FNs_F, bacCut_FNs_R, orients_16S, 61)

## Filtering reads with dada2
### Making file path for filt output
bacFilt_path <- "data/raw/HN00293373/BacteriaReads/filtered"
### File outputs for cutadapt
bacFilt_output_F <- file.path(bacFilt_path, basename(bac_FNs_F))
bacFilt_output_R <- file.path(bacFilt_path, basename(bac_FNs_R))

filter_output <- filterAndTrim(
  fwd = bacCut_FNs_F, filt = bacFilt_output_F,
  rev = bacCut_FNs_R, filt.rev = bacFilt_output_R,
  truncLen=c(240,160),  minLen = 50,
  maxN = 0, maxEE = c(2,5), truncQ = 2,
  rm.phix = TRUE, compress = TRUE, multithread = FALSE
)

## Sample inference and Merging paired reads
bac_errF <- learnErrors(bacFilt_output_F)
bac_errR <- learnErrors(bacFilt_output_R)
bac_dadaF <- dada(bacFilt_output_F, err=bac_errF)
bac_dadaR <- dada(bacFilt_output_R, err=bac_errR)
bac_merged <- mergePairs(bac_dadaF, bacFilt_output_F, 
                         bac_dadaR, bacFilt_output_R, verbose=TRUE)

## Removing Chimeras
bac_seqtab <- bac_merged %>%
  makeSequenceTable() %>%
  removeBimeraDenovo(method="consensus", multithread=TRUE, verbose=TRUE)

## Tracking read counts throughout samples
# track <- cbind(filter_output, sapply(bac_dadaF, getN), sapply(bac_dadaR, getN), sapply(bac_merged, getN), rowSums(bac_seqtab))
# colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
# rownames(track) <- bac_sample_names


## 4. Taxonomy Assignment (compare DECIPHER and dada2)====
ranks <- c("kingdom", "phylum", "class", "order", "family", "genus", "species") 

### 4-1a Bacteria: dada2 silva (from https://benjjneb.github.io/dada2/training.html)
bac_tax_silva <- bac_seqtab %>%
  assignTaxonomy("data/raw/taxaref_data/silva_nr99_v138.2_toSpecies_trainset.fa.gz")
check_taxa(bac_tax_silva)  # genus 15% NA, sp. 44% NA
bac_silva_ps <- microbiome_ps(bac_seqtab, bac_tax_silva)
write_phyloseq(bac_silva_ps, "data/processed/MicroCommunityData/", "bacteria_silva")

### 4-1b Bacteria: decipher silva (from https://decipher.codes/Downloads.html)
bac_dtax_silva <- bac_seqtab %>% 
  decipher_taxa("data/raw/taxaref_data/SILVA_SSU_r138.2_v2.RData")
check_taxa(bac_dtax_silva) # genus 17% NA, no sp. data
bac_rdp_ps <- microbiome_ps(bac_seqtab, bac_tax_RDP)

### 4-2a Bacteria: dada2 RDP
bac_tax_RDP <- bac_seqtab %>%
  assignTaxonomy("data/raw/taxaref_data/rdp_19_toSpecies_trainset.fa.gz") 
check_taxa((bac_tax_RDP)) # genus 12% NA, sp. 58% NA
bac_rdp_ps <- microbiome_ps(bac_seqtab, bac_tax_RDP)

### 4-2b Bacteria: decipher RDP(mod)
bac_dtax_RDP <- bac_seqtab %>%
  decipher_taxa("data/raw/taxaref_data/RDP_TrainingSet_v18-mod.RData") 
check_taxa((bac_tax_RDP)) # genus 12% NA, sp. 58% NA
bac_rdp_ps <- microbiome_ps(bac_seqtab, bac_tax_RDP)


