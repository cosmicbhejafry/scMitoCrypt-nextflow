
https://github.com/showteeth/GEfetch2R/tree/main
runs SRR9004325 and SRR9004326

nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -stub -resume -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)"

cd exampleDataset
nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs -resume -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)"

chmod +x ~/scMitoCrypt-nextflow/pipeline/bin/rename_10x.py (need to make any new python scripts executabl)