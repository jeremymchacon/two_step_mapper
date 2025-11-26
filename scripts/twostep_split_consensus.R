rm(list = ls())
library(readr)
library(tidyr)
library(stringr)
library(Biostrings)
library(dplyr)
library(ggplot2)


args <- commandArgs(trailingOnly = TRUE)
ref_fasta = "/projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/ref/multi_reference.fasta"
ref_fasta= args[1] # /projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/ref/multi_reference.fasta
ref_tbl_path = "/projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/ref/taxon_reference_table.tsv"
ref_tbl_path = args[2] # 
abundance_dir = "/projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/test_out/"
abundance_dir = args[3] 

ref = read_tsv(ref_tbl_path)
fa <- readDNAStringSet(ref_fasta)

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


consensus_path = paste0(abundance_dir, "/consensus.fasta")
if (!file.exists(consensus_path)){
  print("no consensus in this directory, exiting early")
  q(status = 0)
}
consensus = Biostrings::readDNAStringSet(consensus_path)
consensus_data = data.frame(accession = names(consensus)) %>%
  left_join(ref)
for (taxid in unique(consensus_data$taxon)){
  these_accessions = consensus_data$accession[consensus_data$taxon == taxid]
  this_fasta = consensus[these_accessions]
  
  species_name =consensus_data$species[consensus_data$taxon == taxid][1]
  species_name = str_remove_all(species_name, " ")
  species_name = str_remove_all(species_name, "-")
  species_name = str_remove_all(species_name, "_")
  species_name = str_remove_all(species_name, "\\.")
  species_name = str_remove_all(species_name, "\\[")
  species_name = str_remove_all(species_name, "\\]")
  species_name = str_remove_all(species_name, "\\(")
  species_name = str_remove_all(species_name, "\\)")
  
  # add back the full names
  names(this_fasta) = consensus_data$accession_headers[consensus_data$accession %in% these_accessions]
  outfile = paste0(abundance_dir,  "/", taxid, "_", species_name, ".fasta")
  writeXStringSet(this_fasta, outfile)
}
### here I'll read the idxstats data, and the depth data


idxstats = read_tsv(paste0(abundance_dir, "/idxstats.tsv"),
                             col_names = c("accession", "length", "reads", "mismatches")) %>%
                      filter(accession != "*") %>%
  left_join(ref)

hits = idxstats %>%
  group_by(taxon, project) %>%
  summarize(counts = sum(reads)) %>%
  ungroup() %>%
  group_by( taxon) %>%
  slice_max(counts, n = 1) %>% 
  ungroup() %>%
  filter(counts > 100) %>%
  left_join(abundance)

hits %>%
  select( taxon, project, accession_headers, counts,species, species_reduced) %>%
  write_tsv(paste0(abundance_dir, "/bwa_hits_by_taxon.tsv"),append = TRUE)


depth = read_tsv(paste0(abundance_dir, "/depths.tsv"),
                           col_names = c("accession", "position", "depth"))
depth = depth %>% left_join(ref) %>% left_join(hits)
depth_table = data.frame()
for (curr_project in unique(depth$project)){
  sub_dat =  depth %>%
    filter(project == curr_project) 
  
  depth_table =  depth_table %>%
    rbind(sub_dat %>%
                        group_by( taxon, project,species, species_reduced) %>%
                        summarize(covered_bases = sum(depth > 0),
                                  total_bases = length(depth),
                                  coverage = covered_bases / total_bases)
    )
  species_name = sub_dat$species[1]
  species_name = str_remove_all(species_name, " ")
  species_name = str_remove_all(species_name, "-")
  species_name = str_remove_all(species_name, "_")
  species_name = str_remove_all(species_name, "\\.")
  species_name = str_remove_all(species_name, "\\[")
  species_name = str_remove_all(species_name, "\\]")
  species_name = str_remove_all(species_name, "\\(")
  species_name = str_remove_all(species_name, "\\)")
  plt = sub_dat%>%
    ggplot(aes(x = position/1000, y = depth))+
    geom_line(linewidth = 0.25)+
    facet_wrap(~accession, nrow = 1, scales = "free_x")+
    theme_minimal(4)+
    theme(axis.text.x = element_blank(),
          axis.title.x = element_blank(),
          panel.border = element_rect(fill = "transparent"))+
    labs(title = species_name)
  
  species_name = paste0(sub_dat$taxon[1], "_",  species_name)
  outfile = paste0(abundance_dir, "/",species_name, "_coverage.png")
  ggsave(outfile,width = 3, 
         plot = plt, height = 0.4,dpi = 300)
}

depth_table %>%
  readr::write_tsv(paste0(abundance_dir, "/bwa_coverage_table.tsv"))
