This folder will teach you how to download genome fasta and gtf files from Ensemble (our preferred genome repository) and use cellranger to create a cellranger compatible reference genome, as well parse the Ensemble genome to find mtDNA gene locations and synonymous/non-synonymouse mutations.

To install cellranger follow the instructions here: https://www.10xgenomics.com/support/software/cell-ranger/latest/tutorials/cr-tutorial-in. Do not install the 10x default reference genomes (it defeats the purpose of this tutorial), this tutorial will show the basics fo genome masking for NUMTS which is not covered by the 10x reference. Once you have installed cellranger, anywhere you see CELLRANGER_DIR use the path you have installed into.

Download ensembl genomes:

To get a genome from ensembl go to https://www.ensembl.org/info/data/ftp/index.html and use the table to find the species you are interested in - in this case it is mouse. Then use the FASTA and GTF links in the table to access the ftp links. For the FASTA file, you should download the file ending ...dna.primary_assembly.fa.gz. This file gives you the main chromosome assemblies and not a bunch of unknown scaffolds which is in the other files. For the GTF file you only need the file ending in only ...gtf.gz. You can download both these files with wget from the login node (example command for gtf: wget https://ftp.ensembl.org/pub/release-111/gtf/mus_musculus/Mus_musculus.GRCm39.111.gtf.gz).

Mask genome:

Now that you have downloaded the needed files we will the large NUMT on chromosome 1 in the mouse genome which affects alignment. There is a .bed file provided in this repo with the coordinates of the NUMT, if in future you want to mask a different region, you can create your own .bed file with new lines needing the structure:
CHROMOSOME START_COORD END_COORD
To mask a reference genome, first unzip your fasta file with gunzip, then use bedtools maskfasta (documentation https://bedtools.readthedocs.io/en/latest/content/tools/maskfasta.html). Your sample command for this tutorial is bedtools maskfasta -fi Mus_musculus.GRCm39.dna.primary_assembly.fa -bed NUMT_mask.bed -fo Mus_musculus_MASKED.GRCm39.dna.primary_assembly.fa. You should now delete the original fasta file.

Create reference genome:

With this masked reference genome you can now run makeGenome.sh

Now if this generates you a folder named Mouse_MASKED then congratulations! In future you can use this directory whenever GENOME_DIR appears in script. However the group has used many genomes over the years, and we have generated a directory for them which should have multiple species in. Ask someone in the group if this is still the case and they will give you the file path to these genomes.

Parsing mitochondrial genomes:

The notebook Genome_Parsing.ipynb is a notebook with instructions on how to convert .fasta and .gtf into some commonly used dataframes, follow the instructions inside if you are interested.
