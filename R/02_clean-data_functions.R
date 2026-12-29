
###
clean_sampleID <- function(x) {
  x %>%
    mutate(SampleID = str_remove(SampleID, "_P.[:graph:]+$")) %>%
    separate_wider_delim(SampleID, "_", names = c("primer", "SampleID"), too_many = "merge") %>%
    mutate(Site = str_remove(SampleID, "_[:graph:]+")) %>%
    mutate(Site = str_remove_all(Site, "[:digit:]")) %>%
    select(SampleID, Site, primer, everything())
}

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