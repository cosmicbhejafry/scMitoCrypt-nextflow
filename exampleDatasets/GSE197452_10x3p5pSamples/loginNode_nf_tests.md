cd to this dir

STUB RUN
nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -stub --samplesheet sample_list.csv --outdir results_stub -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)"

STUB RUN WITH LOCAL PROFILE
nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile local -stub --outdir results_stub -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)"

nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile local -stub --outdir results_stub -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)" -ansi-log false

TEST RUN WITH SMALL DOWNLOAD
nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs --samplesheet sample_list.csv --max_spots 5000 --outdir results_test -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)-test/"

TEST RUN WITH SMALL DOWNLOAD AND RESUME
nextflow run ~/scMitoCrypt-nextflow/pipeline/main.nf -profile pbs --samplesheet sample_list.csv --max_spots 5000 --outdir results_test -work-dir "$EPHEMERAL/nf-work/$(basename $PWD)-test/" -resume
