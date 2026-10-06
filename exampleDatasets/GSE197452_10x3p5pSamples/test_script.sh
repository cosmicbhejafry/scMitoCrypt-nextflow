#!/bin/bash
#PBS -N nf_exampleDataset
#PBS -l select=1:ncpus=1:mem=4gb
#PBS -l walltime=24:00:00

cd $PBS_O_WORKDIR
module load Nextflow/25.10.2

# only run it with 5mil spots for quickly checking if the rest of the pipeline is working properly or not
nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs -c test.config \
    --samplesheet sample_list.csv --max_spots 5000000 \
    --outdir results_test -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)-script/" \
    -resume -ansi-log false