rm(list = ls())
library(readr)
library(tidyr)
library(stringr)
library(Biostrings)
library(dplyr)

### Right now, this gets one top hit per taxid. If we want more clarity,
### we should use more specific taxids. This is especially apparent in the 
### adenovirus C's


args <- commandArgs(trailingOnly = TRUE)
ref_fasta = "/projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/ref/multi_reference.fasta"
ref_fasta= args[1] # /projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/ref/multi_reference.fasta
ref_tbl_path = "/projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/ref/taxon_reference_table.tsv"
ref_tbl_path = args[2] # 
abundance_dir = "/projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/test_out/"
abundance_dir = args[3] 


ref = read_tsv(ref_tbl_path)


abundance = read_tsv(paste0(abundance_dir, "/", "abundance.tsv")) %>%
                      dplyr::rename(accession = target_id) %>% 
                      filter(est_counts > 0) %>%
            left_join(ref)

top_projects = abundance %>%
  group_by(taxon, project) %>%
  summarize(counts = sum(est_counts)) %>%
  ungroup() %>%
  group_by(taxon) %>%
  slice_max(counts, n = 1) %>% 
  ungroup() %>%
  filter(counts > 100) %>%
  left_join(abundance)


# now, iterate through each sample, and make a ${sample}_multiref.fa, and save the projects data f omr this sample
fa <- readDNAStringSet(ref_fasta)


outname = paste0(abundance_dir, "/multiref.fa")
top_projects %>% 
  write_tsv(paste0(abundance_dir,  "/kallisto_hits.tsv"))

sample_projects = top_projects %>% 
  pull(project) %>%
  unique()
sample_accessions = ref$accession_headers[ref$project %in% sample_projects] %>%
  str_sort()
this_ref = fa[sample_accessions]
writeXStringSet(this_ref, outname)


