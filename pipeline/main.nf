#!/usr/bin/env nextflow

process DOWNLOAD {
    tag "${sample}:${srr}"
    maxForks 4                     // max 4 downloads at once

    input:
    tuple val(sample), val(srr)

    output:
    tuple val(sample), val(srr), path("${srr}_*.fastq.gz", arity: '2..*') 
    // require at least 2 fastq's to be downloaded per SRR

    script:
    """
    prefetch ${srr} --force all --max-size 150G --output-directory .
    vdb-validate ${srr}/${srr}.sra
    fastq-dump --gzip --split-files --outdir . ${params.max_spots ? "-X ${params.max_spots}" : ''} ${srr}/${srr}.sra 
    rm -rf ${srr}

    for f in ${srr}_*.fastq.gz; do
        if [ -z "\$(zcat "\$f" | head -1)" ]; then
            echo "ERROR: \$f is empty" >&2
            exit 1
        fi
    done
    """
    // might need to modify vdb-validate to .sra* incase .sralite files come up, or modify vdb-config
    // the last loop essentially checks if each fastq is non empty / raises an error if any are empty

    stub:
    """
    touch ${srr}_1.fastq.gz ${srr}_2.fastq.gz ${srr}_3.fastq.gz
    """
}

workflow {
    srrs = Channel.fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, row.srr) }

    srrs.view() // comment out after testing

    DOWNLOAD(srrs)

    DOWNLOAD.out.view() // comment out after testing

    per_sample = DOWNLOAD.out.groupTuple()
        .map { sample, srr_list, files -> tuple(sample, srr_list, files.flatten()) }

    per_sample.view()
}

// beforeScript = 'eval "$(~/anaconda3/bin/conda shell.bash hook)"'