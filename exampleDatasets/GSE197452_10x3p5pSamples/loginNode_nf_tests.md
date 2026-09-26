cd to this dir

nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -stub --samplesheet sample_list.csv --outdir results_stub -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)"

nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs --samplesheet sample_list.csv --max_spots 5000 --outdir results_test -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)-test/"

nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs --samplesheet sample_list.csv --max_spots 5000 --outdir results_test -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)-test/" -resume
