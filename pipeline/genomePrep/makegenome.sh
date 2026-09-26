#!/bin/sh
#PBS -N genomeCreate
#PBS -l walltime=24:00:00
#PBS -l select=1:ncpus=16:mem=80gb

set -e

module load anaconda3/personal
source activate bioinf

export CELLRANGER_DIR=$HOME/software/cellranger/cellranger-7.1.0
export PATH=$CELLRANGER_DIR:$PATH

ANIMAL='Mouse_MASKED'

GENOME_LOC="$PBS_O_WORKDIR"
OUTPUT_FOLDER="$PBS_O_WORKDIR/$ANIMAL"

echo 'Unzipping Genomes'

cp $GENOME_LOC/*.fa $ANIMAL.fa
cp $GENOME_LOC/*.gtf.gz $ANIMAL.gtf.gz

gunzip "$ANIMAL.gtf.gz"

ls $GENOME_LOC

echo 'Making GTF'

# This cellranger command filters your gtf down to its most useful form, and will be used as input to the mkref command
cellranger mkgtf $ANIMAL.gtf ${ANIMAL}.filtered.gtf \
                   --attribute=gene_biotype:protein_coding \
                   --attribute=gene_biotype:lncRNA 

echo 'Making Genome'
cellranger mkref --ref-version="testGenome" --genome=$ANIMAL --fasta="$ANIMAL.fa" --genes="$ANIMAL.filtered.gtf" --memgb=80 --nthreads=16

ls

cp -r $ANIMAL $OUTPUT_FOLDER

echo 'Done!'
