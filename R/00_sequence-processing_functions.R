p_load(ShortRead, tidyverse, dada2, Biostrings, DECIPHER, phyloseq, roxygen2, devtools)
view <- tibble::view

check_fastq <- function(path, n) {
  y <- path %>% 
    list.files(pattern = "\\.fastq\\.gz$", full.names = TRUE) %>%
    sort() %>%
    as.data.frame() %>%
    slice(n) %>%
    as.character()
  print(basename(y), quote = FALSE)
  y %>%
    readFastq() %>%
    sread()
}

allOrients <- function(primer) {
  # Create all orientations of the input sequence
  require(Biostrings)
  dna <- DNAString(primer)  # The Biostrings works w/ DNAString objects rather than character vectors
  orients <- c(Forward = dna, 
               Complement = Biostrings::complement(dna), 
               Reverse = Biostrings::reverse(dna),
               RevComp = Biostrings::reverseComplement(dna))
  return(sapply(orients, toString))  # Convert back to character vector
}

primerHits <- function(primer, fn) {
  # Counts number of reads in which the primer is found
  nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
  return(sum(nhits > 0))
}

primer_hits <- function(fwd, rev, orients, num) {
  colnames(orients) <- "sequence"
  both_orients <- orients %>%
    rownames_to_column("name") %>%
    separate_wider_delim(name, delim=".", names = c("primer", "orientation"))
  
  fwd_orients <- both_orients %>%
    filter(primer == "fwd") %>%
    select(-primer) %>%
    column_to_rownames("orientation") %>%
    lapply(as.character) %>%
    unlist(use.names = TRUE) %>%
    as.character() %>%
    as.list()
  names(fwd_orients) <- c("Forward", "Complement", "Reverse", "RevComp")
  
  rev_orients <- both_orients %>%
    filter(primer == "rev") %>%
    select(-primer) %>%
    column_to_rownames("orientation") %>%
    lapply(as.character) %>%
    unlist(use.names = TRUE) %>%
    as.character() %>%
    as.list()
  names(rev_orients) <- c("Forward", "Complement", "Reverse", "RevComp")
  
  fwd[[num]] %>%
    basename() %>%
    print(quote = FALSE)
  rbind(
    FWD.ForwardReads = sapply(fwd_orients, primerHits, fn = fwd[[num]]), 
    FWD.ReverseReads = sapply(fwd_orients, primerHits, fn = rev[[num]]),
    REV.ForwardReads = sapply(rev_orients, primerHits, fn = fwd[[num]]), 
    REV.ReverseReads = sapply(rev_orients, primerHits, fn = rev[[num]])
  )
}

getN <- function(x) {
  x %>%
    getUniques() %>%
    sum()
  }

#' @title Creates taxonomy table using the DECIPHER package.
#' 
#' @description
#' This function generates a taxonomy table using the DECIPHER package, with an output 
#' similar to assignTaxonomy().
#' Don't forget to set ranks! ranks <- c(domain, phylum, ... etc.)
#' 
#' @param seqtab Sequence table. Usually removeBimeraDenovo() output.
#' @param tax_data File path for taxonomy reference data. Usually an .RData file.
#' @returns Taxonomy assignment table.
#' @export
#' @examples
#' microbiome_ps(seqtab.nochim, "data/raw/taxaref_data/SILVA_SSU_r138.2_v2.RData")
decipher_taxa <- function(seqtab, tax_data) {
  dna <- seqtab %>%
    getSequences() %>%
    DNAStringSet()
  load(tax_data)
  ids <- IdTaxa(dna, trainingSet, strand="top", processors=NULL, verbose=TRUE)
  taxid <- t(sapply(ids, function(x) {
    m <- match(ranks, x$rank)
    taxa <- x$taxon[m]
    taxa[startsWith(taxa, "unclassified_")] <- NA
    taxa
  }))
  colnames(taxid) <- ranks
  rownames(taxid) <- getSequences(seqtab)
  taxid
}

#' @title Brief summary of a taxonomy table.
#' 
#' @description
#' This function calculates and prints the three most common species and genus in 
#' the taxonomy table, as well as the prevalence of unclassified or unknown sequences 
#' ("NA").
#' 
#' @param taxtable Taxonomy table. Usually assignTaxonomy() or decipher_taxa() output.
#' @export
#' @examples
#' microbiome_ps(taxa)
check_taxa <- function(taxtable) {
  count <- dplyr::count
  taxa.print <- taxtable %>%
    as.data.frame()
  rownames(taxa.print) <- NULL
  colnames(taxa.print) <- colnames(taxa.print) %>%
    str_to_lower() 
  
  # Create count tables
  count_sp <- taxa.print %>%
    count(species, sort = TRUE) %>%
    mutate(freq = n / sum(n) * 100) %>%
    mutate(freq3 = signif(freq, digits = 3))
  count_gn <- taxa.print %>%
    count(genus, sort = TRUE) %>%
    mutate(freq = n / sum(n) * 100) %>%
    mutate(freq3 = signif(freq, digits = 3))
  
  # NA values
  NA_sp <- count_sp %>%
    filter(is.na(species))
  NA_gn <- count_gn %>%
    filter(is.na(genus))
  
  gn_output <- count_gn %>%
    filter_out(is.na(genus)) %>%
    head(n=3) %>% 
    rbind(NA_gn) %>%
    str_glue_data("Genus {genus}: {freq3}%")
  sp_output <- count_sp %>%
    filter_out(is.na(species)) %>%
    head(n=3) %>% 
    rbind(NA_sp) %>%
    str_glue_data("Species {species}: {freq3}%")
  
  # Generate output message
  cat(" Top 3 Genus (+ NA) \n")
  print(gn_output)
  cat("\n Top 3 Species (+ NA)\n")
  print(sp_output)
}

#' @title Creates phyloseq object and stores reference sequences.
#' 
#' @description
#' This function combines a sequence table and a taxonomy table to create a phyloseq 
#' object. It also uses ASV IDs instead of the full DNA sequence. Original DNA sequences
#' are saved in the phyloseq object and can be retrieved by using refseq().
#' 
#' @param seqtab Sequence table. Usually removeBimeraDenovo() output.
#' @param tax Taxonomy table. Usually assignTaxonomy() or decipher_taxa() output.
#' @returns phyloseq object, with OTU and Taxonomy tables, and reference sequence information.
#' @export
#' @examples
#' microbiome_ps(seqtab.nochim, taxa)
microbiome_ps <- function(seqtab, tax) {
  ps1 <- phyloseq(otu_table(seqtab, taxa_are_rows = FALSE), 
                  tax_table(tax))
  
  # Adding reference sequence to phyloseq
  refseq <- ps1 %>%
    taxa_names() %>%
    DNAStringSet()
  names(refseq) <- ps1 %>%
    taxa_names()
  ps2 <- merge_phyloseq(ps1, refseq)
  taxa_names(ps2) <- str_c("ASV", seq(ntaxa(ps2)))
  ps2
}

#' @title Writes phyloseq object to file path.
#' 
#' @description
#' This function saves OTU, and tax tables as .tsv files. Also saves refseq as
#' a FASTA txt file. Does not access sample data.
#' 
#' @param ps phyloseq object. Usually microbiome_ps() output.
#' @param path Folder or directory to save to.
#' @param filename Filename used to identify output
#' @returns (filename)_refseq.txt, (filename)_otutab.tsv, (filename)_taxtab.tsv
#' @export
#' @examples
#' write_phyloseq(ps, "data/", "soilmicrobiome")
write_phyloseq <- function(ps, path, filename) {
  refseq_file <- file.path(path, str_c(filename, "_refseq.txt"))
  otutab_file <- file.path(path, str_c(filename, "_otutab.tsv"))
  taxtab_file <- file.path(path, str_c(filename, "_taxtab.tsv"))
  
  ps %>%
    refseq() %>%
    writeXStringSet(filepath = refseq_file, format = "fasta")
  
  ps %>%
    otu_table() %>%
    as.data.frame() %>%
    rownames_to_column("SampleID") %>%
    write_tsv(otutab_file)
  
  ps %>%
    tax_table() %>%
    as.data.frame() %>%
    rownames_to_column("ASVID") %>%
    write_tsv(taxtab_file)
}
