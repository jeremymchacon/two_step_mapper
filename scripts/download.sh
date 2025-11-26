#!/bin/bash
set -euo
# this downloads all the complete Refseq genomes for a taxon id

# this apptainer has kallisto, bwa, samtools, ncbi-datasets, and R with all the requirements
# these are exported in two_step_mapper: apptainer_path, and pipeline_dir
path_to_apptainer=${apptainer_path}
r_script=${pipeline_dir}/scripts/generate_multifasta_and_lookup_table.R

if [ "$1" = "" ]; then
    echo "no input csv given, please supply one with -i, exiting"
    exit 1
fi
if [ "$2" = "" ]; then
    echo "no outdir given, please supply one with -o, exiting"
    exit 1
fi


csv=$(realpath $1)
outdir=$(realpath $2)


# get and show the taxids
taxids=($(tail -n +2 $csv | cut -d"," -f3))
echo "taxon ids to be downloaded:"
echo ${taxids[@]}
if [[ "${#taxids[@]}" -eq 0 ]]; then
    echo "ERROR: No tason ids found in third column of csv! the csv should look like: 
    family,species,taxid
    Adenoviridae,Human mastadenovirus A,129875
    Adenoviridae,Human mastadenovirus B,108098
    Adenoviridae,Human mastadenovirus C,129951
    
    exiting.
"
exit 1
fi




mkdir -p $outdir
mkdir -p $outdir/zip_files
mkdir -p $outdir/datasets

_get_common_bind_paths() {
    echo "-B"
    echo "${outdir}:${outdir}"
    echo "-B"
    echo "${pipeline_dir}:${pipeline_dir}"
    echo "-B"
    echo "/scratch.local:/scratch.local"
}
export -f _get_common_bind_paths

datasets() {
    local bind_paths=()
    mapfile -t bind_paths < <(_get_common_bind_paths)
    apptainer exec "${bind_paths[@]}" "${path_to_apptainer}" datasets "$@"
}

Rscript() {
    local bind_paths=()
    mapfile -t bind_paths < <(_get_common_bind_paths)
    apptainer exec "${bind_paths[@]}" "${path_to_apptainer}" Rscript "$@"    
}

cd $outdir/zip_files
for taxon_id in "${taxids[@]}"; do


    if [ ! -f ${taxon_id}_refseq.zip ]; then
    echo "Downloading RefSeq for $taxon_id..."

        datasets download genome taxon $taxon_id \
            --assembly-source RefSeq \
            --assembly-version latest \
            --assembly-level complete \
            --exclude-atypical \
            --exclude-multi-isolate \
            --include genome \
            --filename "${taxon_id}_refseq.zip"
    else
        echo "already downloaded, skipping $taxon_id"
    fi
done


for taxon_id in "${taxids[@]}"; do

    if [ ! -d ${outdir}/datasets/${taxon_id} ]; then
    
        if [ ! -f ${taxon_id}_refseq.zip ]; then
            echo "zip file not found, skipping..."
        else
            unzip "${taxon_id}_refseq.zip" -d ${outdir}/datasets/${taxon_id}
        fi
    else
        echo "$taxon_id} already unzipped, skipping..."
    fi
done



echo "starting R script"
Rscript "${r_script}" "${csv}" "${outdir}/datasets" "${outdir}"

rm -r "${outdir}/zip_files"
rm -r "${outdir}/datasets"

echo "done"