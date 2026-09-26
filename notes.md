
https://github.com/showteeth/GEfetch2R/tree/main
runs SRR9004325 and SRR9004326

cd exampleDataset
nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs -resume \
    -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)"
