#!/bin/bash
#PBS -N nf_exampleDataset
#PBS -l select=1:ncpus=1:mem=4gb
#PBS -l walltime=48:00:00

cd $PBS_O_WORKDIR
module load Nextflow/25.10.2

# nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf \
#     -profile pbs \
#     -resume \
#     --samplesheet samplesheet.csv \
#     -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)" \
#     -c dataset.config

nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs \
    --samplesheet sample_list.csv --outdir results_sh \ 
    -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)-script/" \ 
    -resume
