# Referenced: Nakanome script and DADA2 Pipeline Tutorial v1.16
# (https://benjjneb.github.io/dada2/tutorial.html)
# Prep ====
p_load(ShortRead, tidyverse, dada2, Biostrings, DECIPHER, phyloseq)
# Divided fungal and bacteria FASTQ files
source("R/00_sequence-processing_functions.R")

# Fungi =====
## 1. Checking reads using ShortRead ====
check_fastq("data/raw/HN00293373/FungiReads/", 61)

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
funTrim_path <- "data/raw/HN00293373/FungiReads/trimmed/"
fun_FNs_F <- funTrim_path %>%
  list.files(pattern = "P\\.forward\\.fastq\\.gz$", full.names = TRUE) %>%
  sort()
fun_FNs_R <- funTrim_path %>%
  list.files(pattern = "P\\.reverse\\.fastq\\.gz$", full.names = TRUE) %>%
  sort()
fun_sample_names <- fun_FNs_F %>%
  basename() %>%
  map(str_remove, "_P.([:alpha:]+)\\.fastq\\.gz$")

## Inspecting read quality
plotQualityProfile(fun_FNs_F[61:64])
plotQualityProfile(fun_FNs_R[61:64])

fwd_ITS <- "CTHGGTCATTTAGAGGAASTAA"  #ITS1F_KYO1
rev_ITS <- "TTYRCTRCGTTCTTCATC"  #ITS2_KYO2

fwd_ITS_orients <- allOrients(fwd_ITS)
rev_ITS_orients <- allOrients(rev_ITS)
orients_ITS <- c(fwd = fwd_ITS_orients, rev = rev_ITS_orients) %>%
  as.data.frame()

primer_hits(fun_FNs_F, fun_FNs_R, orients_ITS, 61)
## Removing adapter sequences from sequencing reads w/ cutadapt
## file from (https://github.com/marcelm/cutadapt/releases)
## I downloaded cutadapt.exe v4.0 in GitHub and put into root dir. Include cutadapt in .gitignore
cutadapt <- "cutadapt.exe"
system2(cutadapt, args = "--version")

### Making file path for cutadapt output
funCut_path <- "data/raw/HN00293373/FungiReads/cutadapt"
if(!dir.exists(funCut_path)) dir.create(funCut_path)
### File outputs for cutadapt
funCut_output_F <- file.path(funCut_path, basename(fun_FNs_F))
funCut_output_R <- file.path(funCut_path, basename(fun_FNs_R))

### RevComp of ITS Primer
fwd_ITS_rc <- fwd_ITS %>%
  dada2::rc()
rev_ITS_rc <- rev_ITS %>%
  dada2::rc()
fwd_ITS_cut <- paste("-g", fwd_ITS, "-a", rev_ITS_rc, sep = " ")
rev_ITS_cut <- paste("-g", rev_ITS, "-a", fwd_ITS_rc, sep = " ")

### Run Cutadapt
for(i in seq_along(fun_FNs_F)) {
  system2(cutadapt, args = c(
    fwd_ITS_cut, rev_ITS_cut, "-n", 2, # -n 2 required to remove FWD and REV from reads
    "-o", funCut_output_F[i], "-p", funCut_output_R[i], # output files
    fun_FNs_F[i], fun_FNs_R[i])) # input files
}

### Checking cutadapt output
#### fun_HSO1_B1 Fwd Read
check_fastq("data/raw/HN00293373/FungiReads/", 121)
check_fastq("data/raw/HN00293373/FungiReads/cutadapt/", 122)
#### fun_HSO1_B1 Rev Read
check_fastq("data/raw/HN00293373/FungiReads/", 121)
check_fastq("data/raw/HN00293373/FungiReads/cutadapt/", 122)

# Filenames for cutadapt outputs
funCut_FNs_F <- funCut_path %>%
  list.files(pattern = "P\\.forward\\.fastq\\.gz$", full.names = TRUE) %>%
  sort()
funCut_FNs_R <- funCut_path %>%
  list.files(pattern = "P\\.reverse\\.fastq\\.gz$", full.names = TRUE) %>%
  sort()
primer_hits(funCut_FNs_F, funCut_FNs_R, orients_ITS, 61)

## Filtering reads with dada2
### Making file path for filt output
funFilt_path <- "data/raw/HN00293373/FungiReads/filtered"
### File outputs for cutadapt
funFilt_output_F <- file.path(funFilt_path, basename(fun_FNs_F))
funFilt_output_R <- file.path(funFilt_path, basename(fun_FNs_R))

filter_output <- filterAndTrim(
  fwd = funCut_FNs_F, filt = funFilt_output_F,
  rev = funCut_FNs_R, filt.rev = funFilt_output_R,
  truncLen=c(240,160),  minLen = 50,
  maxN = 0, maxEE = c(2,5), truncQ = 2,
  rm.phix = TRUE, compress = TRUE, multithread = FALSE
)

## Sample inference and Merging paired reads
fun_errF <- learnErrors(funFilt_output_F)
fun_errR <- learnErrors(funFilt_output_R)
fun_dadaF <- dada(funFilt_output_F, err=fun_errF)
fun_dadaR <- dada(funFilt_output_R, err=fun_errR)
fun_merged <- mergePairs(fun_dadaF, funFilt_output_F, 
                         fun_dadaR, funFilt_output_R, verbose=TRUE)

## Removing Chimeras
fun_seqtab <- fun_merged %>%
  makeSequenceTable() %>%
  removeBimeraDenovo(method="consensus", multithread=TRUE, verbose=TRUE) 
# about half the sequence table is empty

## Tracking read counts throughout samples
# track <- cbind(filter_output, sapply(fun_dadaF, getN), sapply(fun_dadaR, getN), sapply(fun_merged, getN), rowSums(fun_seqtab))
# colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
# rownames(track) <- fun_sample_names


## 4. Taxonomy Assignment (compare DECIPHER and dada2)====
ranks <- c("kingdom", "phylum", "class", "order", "family", "genus", "species") 

### 4a. SILVA 26S dada2
fun_tax_silva26 <- fun_seqtab %>%
  assignTaxonomy("data/raw/taxaref_data/SILVA_LSUfungi_nr99_v138_2_toSpecies_trainset.fasta")
check_taxa(fun_tax_silva)  # genus 88% NA, sp. 88% NA

### 4b. SILVA 18S dada2
fun_tax_silva18 <- fun_seqtab %>%
  assignTaxonomy("data/raw/taxaref_data/SILVA_SSUfungi_nr99_v138_2_toSpecies_trainset.fasta")
check_taxa(fun_tax_silva18)  # genus 46.8% NA, sp. 46.8% NA

### 4c. UNITE Decipher
fun_tax_unite <- fun_seqtab %>%
  decipher_taxa("data/raw/taxaref_data/UNITE_v2025.RData")
check_taxa(fun_tax_unite) # genus 38% NA, sp. 49.3% NA
fun_unite_ps <- microbiome_ps(fun_seqtab, fun_tax_unite)

write_phyloseq(fun_unite_ps, "data/processed/MicroCommunityData/", "fungi_unite")

### 4d. RDP Fungal LSU Decipher
fun_tax_RDP <- fun_seqtab %>%
  decipher_taxa("data/raw/taxaref_data/Fungal_LSU_v11.RData")
check_taxa(fun_tax_RDP) # genus 100% NA, sp. 100% NA

