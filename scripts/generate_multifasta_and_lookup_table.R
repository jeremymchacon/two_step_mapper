rm(list = ls())
library(Biostrings)
library(readr)
library(stringr)
library(dplyr)
####
# This is a redo of making the multifasta, to make it easier to work with,
# especially in a two-step kallisto -> pick projects -> make sub ref -> map order
####

args <- commandArgs(trailingOnly = TRUE)



bespoke_virus_csv = args[1] # paste0(topdir, "/bespoke_human_viruses.csv")
datasets_dir = args[2] # "/projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/datasets"
outdir = args[3] # "/projects/standard/osbor026/shared/RI_analysis/wastewater_genome_pipeline/test_multi_fasta/ref"

tax_tbl = read_csv(bespoke_virus_csv)
print(paste0("table loaded with ", nrow(tax_tbl), " rows"))

tbl = data.frame()
for (i in 1:nrow(tax_tbl)){
  taxon = tax_tbl$taxid[i]
  species = tax_tbl$species[i]
  projects = list.dirs(paste0(datasets_dir,"/", taxon, "/ncbi_dataset/data"),
                       full.names = FALSE, recursive = FALSE)
  for (project in projects){
    fna = list.files(paste0(datasets_dir,"/", taxon, 
                      "/ncbi_dataset/data/", project), pattern = ".fna")

    fna_path = paste0(datasets_dir,"/", taxon, 
                      "/ncbi_dataset/data/", project, "/", fna)
    fasta = Biostrings::readDNAStringSet(fna_path)
    tbl = rbind(tbl,
                data.frame(taxon, species, project, 
                           fna, accession_headers = names(fasta)) %>%
                  mutate(accession = str_split_i(accession_headers, " ", 1)))
  }
}


# make a reduced species name for the filenames
tbl = tbl %>%
  mutate(species_reduced = str_remove(accession_headers, paste0(accession, " "))) %>%
  mutate(species_reduced = str_remove(species_reduced, ", complete genome")) %>%
  mutate(species_reduced = str_remove(species_reduced, ", complete cds")) %>%
  mutate(species_reduced = str_remove(species_reduced, ", complete sequence"))
  

project_tbl = tbl %>%
  select(species, taxon, project, fna) %>%
  distinct()

# make the multifasta
multi_fasta = Biostrings::DNAStringSet()
for (i in 1:nrow(project_tbl)){
  fasta_path = paste0(datasets_dir, "/", project_tbl$taxon[i], 
                                     "/ncbi_dataset/data/", 
                      project_tbl$project[i], "/", project_tbl$fna[i])
  multi_fasta = c(multi_fasta,
                  Biostrings::readDNAStringSet(fasta_path))
}

write_tsv(tbl, paste0(outdir, "/taxon_reference_table.tsv"))
writeXStringSet(multi_fasta, paste0(outdir, "/multi_reference.fasta"))

