#!/bin/bash




# this apptainer has kallisto, bwa, samtools, ncbi-datasets, and R with all the requirements

# these are exported in two_step_mapper: apptainer_path, and pipeline_dir
path_to_apptainer=${apptainer_path}
prep_r_script=${pipeline_dir}/scripts/twostep_prep_kallisto_for_bwa.R
consensus_split_r_script=${pipeline_dir}/scripts/twostep_split_consensus.R

reference_dir=$(realpath $1)
output_dir=$(realpath $2)
R1=$(realpath $3)
R2=$(realpath $4)

if [ ! -f ${reference_dir}/multi_reference.fasta ]; then
    echo "${reference_dir}/multi_reference.fasta not found, did you run two_step_mapper download?"
    exit 1
fi
ref=${reference_dir}/multi_reference.fasta
if [ ! -f ${reference_dir}/taxon_reference_table.tsv ]; then
    echo "${reference_dir}/taxon_reference_table.tsv not found, did you run two_step_mapper download?"
    exit 1
fi

echo "both reference files found..."

if [ ! -d ${output_dir} ]; then
    echo "${output_dir} not found, making it"
    mkdir -p ${output_dir}
fi

if [ ! -f ${R1} ]; then
    echo "${R1} not found, exiting"
    exit 1
fi
if [ ! -f ${R2} ]; then
    echo "${R2} not found, exiting"
    exit 1
fi

echo "both fastq files found"

R1_dir=$(dirname ${R1})


_get_common_bind_paths() {
    echo "-B"
    echo "${reference_dir}:${reference_dir}"
    echo "-B"
    echo "${R1_dir}:${R1_dir}"
    echo "-B"
    echo "/scratch.local:/scratch.local"
    echo "-B"
    echo "${pipeline_dir}:${pipeline_dir}"
}
export -f _get_common_bind_paths

kallisto() {
    local bind_paths=()
    mapfile -t bind_paths < <(_get_common_bind_paths)
    apptainer exec "${bind_paths[@]}" "${path_to_apptainer}" kallisto "$@"
}

Rscript() {
    local bind_paths=()
    mapfile -t bind_paths < <(_get_common_bind_paths)
    apptainer exec "${bind_paths[@]}" "${path_to_apptainer}" Rscript "$@"
}

bwa() {
    local bind_paths=()
    mapfile -t bind_paths < <(_get_common_bind_paths)
    apptainer exec "${bind_paths[@]}" "${path_to_apptainer}" bwa "$@"
}

samtools() {
    local bind_paths=()
    mapfile -t bind_paths < <(_get_common_bind_paths)
    apptainer exec "${bind_paths[@]}" "${path_to_apptainer}" samtools "$@"
}


set -euo pipefail

# index if needed
ref_idx=${ref/.fasta/.idx}
if [ ! -f ${ref_idx} ]; then
    kallisto index -i ${ref_idx} ${ref}
fi


mkdir -p ${output_dir}
cd ${output_dir}

# only repeat if not done
if [ ! -f "${output_dir}/abundance.tsv" ]; then
    kallisto quant \
        -i ${ref_idx} \
        -o ${output_dir} \
        -t 8 \
        "${R1}" "${R2}"  || { echo "kallisto failed for $sample; skipping"; continue; }
else
    echo "already processed..."
fi

### at this point, we want to run the Rscript, which should do two things:
### 1. make the table saying which taxon IDs got hits, summarized to the top project per taxid,
### 2. make a bespoke reference from the top hits

if [ ! -f "${output_dir}/multiref.fa" ]; then
    
    echo "counting project hits and making per-sample refs with get_segment_counts.R"
    Rscript ${prep_r_script} \
        "${reference_dir}/multi_reference.fasta" \
        "${reference_dir}/taxon_reference_table.tsv" \
        "${output_dir}"
else
    echo "making sample-specific ref already complete, continuing..."
fi
### now, go back through each sample. if it has a ${sample}_ref.fasta, map to it, 
### then get stats with idxstats and depth. 


echo "mapping to sample-specific reference and making consensus.."

if [ -f ${output_dir}/multiref.fa ]; then
    # only continute if it wasn't already done
    if [ ! -f "${output_dir}/consensus.fasta" ]; then
        bwa index ${output_dir}/multiref.fa
        bwa mem -t 8 -M ${output_dir}/multiref.fa \
        $R1 $R2 -o ${output_dir}/bwa.sam
    
        # get only non-secondary, non-supplementary
        samtools view -bS -F 0x900 -q 20 ${output_dir}/bwa.sam | \
        samtools sort > ${output_dir}/bwa.bam
        samtools index ${output_dir}/bwa.bam
        samtools consensus -m simple -q -a -c 0.51 -o "${output_dir}/consensus.fasta" ${output_dir}/bwa.bam
        
        f="${output_dir}/consensus.fasta"
        if [ -f "$f" ]; then
            if [ ! -s "$f" ]; then
                echo "Deleting empty consensus file: $f"
                rm "$f"
            fi
        fi
        rm ${output_dir}/bwa.sam
    else
        echo "sample already bwa mapped..."
    fi
fi



echo "getting depths and per-contig coverage (if applicable)..."

if [ -f "${output_dir}/consensus.fasta" ]; then
    if [ ! -f "${output_dir}/depths.tsv" ]; then
        samtools depth -a ${output_dir}/bwa.bam >  ${output_dir}/depths.tsv
        samtools idxstats ${output_dir}/bwa.bam >  ${output_dir}/idxstats.tsv
    else
        echo "depths and idxstats already retrieved..."
    fi
fi

if [ ! -f "${output_dir}/bwa_coverage_table.tsv" ]; then

    echo "splitting consensus by species, getting coverage plots, and making bwa coverage tables"
    Rscript ${consensus_split_r_script} \
        "${reference_dir}/multi_reference.fasta" \
        "${reference_dir}/taxon_reference_table.tsv" \
        "${output_dir}"
fi