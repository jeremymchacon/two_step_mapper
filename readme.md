## two_step_mapper metagenomics mapping

```
two_step_mapper -h
two_step_mapper download -h
two_step_mapper map -h
```

This is an attempt to put the bespoke taxon_id-based metagenomic mapping 
I use into one contained repo / place. 

The point of this is to map to the best hit genome per taxon ID. This lets
you have multiple, e.g. Norovirus GI genomes in your reference, but only end
up using the best match to your data. It does this over multiple taxon IDs 
in a reference. In my case, this is so I can have many genomes per a few dozen
known human pathogens, but only end up with one mapped genome per pathogen.

It spits out consensus genomes and coverage statistics. 

The program relies on an apptainer with all the software in it. It will try to
make the apptainer from the definition file /apptainer/everything.def, but
this relies on you having apptainer in your path. Otherwise you can build that
yourself and put it into /apptainer/everything.sif.

The program has two main modes:

## download

The downloader is used with

```
two_step_mapper download -h
```

This program contains a refseq downloader (that uses NCBI taxon IDs).

The downloader takes in a .csv and an output path and downloads all complete refseq genomes per
taxon id to the output path as multi_reference.fasta. It also makes a metadata tsv
called taxon_reference_table.tsv.

The csv should be a file that looks like this, yes with three columns, yes with a header.
Critically, the third column must be the taxon ids. The actual column names don't matter.
The species will be used in file names later. Family for me is just for reference, sorry
its harcoded. 
```
family,species,taxid
Adenoviridae,Human mastadenovirus A,129875
Adenoviridae,Human mastadenovirus B,108098
Adenoviridae,Human mastadenovirus C,129951
Adenoviridae,Human mastadenovirus D,130310
Adenoviridae,Human mastadenovirus E,130308
Adenoviridae,Human mastadenovirus F,130309
Arenaviridae,Mopeia Lassa virus,300180
Caliciviridae,GI Norovirus,122928
Caliciviridae,GII Norovirus,122929
Coronaviridae,Human coronavirus 229E,11137
Coronaviridae,Human coronavirus NL63,277944
Coronaviridae,Human coronavirus HKU1,290028
Coronaviridae,Betacoronavirus 1 (OC43),694009
Coronaviridae,MERS-CoV,1335626
Coronaviridae,SARS-CoV-2,2697049
```

One is in this repo called "bespoke_human_viruses.csv"

Then, once that is made, run: 


```
two_step_mapper download \
    -o <outdir> \
    -i <path/to/your/csv>
```
e.g.
```
two_step_mapper download \
    -o /scratch.global/$USER/bespoke_reference \
    -i /scratch.global/$USER/bespoke_human_viruses.csv
```


## map

The mapper is used with

```
two_step_mapper map -h
```

Now one can map to `multi_reference.fasta` (one you made above or your own,
with an accompanying taxon_reference_table). 

It requires "taxon_reference_table.tsv" in the reference directory. 

That should have the following columns:
- taxon	- REQUIRED the group variable that a single best project is chosen from
- species - REQUIRED your own ID for the species, used to make file names
- project - REQUIRED e.g. GCF_000846805.1.  the group variable that multiple accession might belong to. This is analogous to one genome
- fna - not strictly necessary, but it shows the filepath where this accession came from
- accession_headers REQUIRED - the FULL header (except ">") of this accession
- accession	- REQUIRED - JUST the accession ID (also excepting ">")
- species_reduced - slightly redundant with species. I use this for longer names than species. I usually parse these from the accession headers

Each accession number (NOT project) needs its own row. E.g. all eight segments of a
flu A project get their own row. 

The map script maps like this:

1) pseudomap using kallisto
2) use an r script to pick the project, per taxon, with the most hits. 
3) make a secondary multi_reference.fasta with only the top hits from #2 (the 
reason for this is because there are often identical regions between projects in
a taxon, and we want just the best one. This does mean that if there really are 
two strains per one of your taxon IDs, only one will get picked. THat means you
should choose your taxon IDs to be the finest resolution possible)
4) map to this subset multi_reference.fasta with bwa mem and make a simple consensus with samtools
5) Use a custom R script to extract consensuses per-taxonID

Usage:

```
two_step_mapper mapper \
    -o <outdir> \
    -r <path/to/your/reference/dir> # this should contain multi_reference.fasta and taxon_reference_table.tsv
    path/to/R1 path/to/R2
```
e.g.
