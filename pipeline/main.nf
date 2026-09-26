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
    def dl = params.max_spots
        ? "fastq-dump --gzip --split-files --outdir . -X ${params.max_spots} ${srr}"
        : """
          prefetch ${srr} --force all --max-size 150G --output-directory .
          vdb-validate ${srr}/${srr}.sra
          fastq-dump --gzip --split-files --outdir . ${srr}/${srr}.sra
          rm -rf ${srr}
          """
    """
    ${dl}

    for f in ${srr}_*.fastq.gz; do
        if [ -z "\$(zcat "\$f" | head -1)" ]; then
            echo "ERROR: \$f is empty" >&2
            exit 1
        fi
    done
    """

    // prefetch ${srr} --force all --max-size 150G --output-directory .
    // vdb-validate ${srr}/${srr}.sra
    // fastq-dump --gzip --split-files --outdir . ${params.max_spots ? "-X ${params.max_spots}" : ''} ${srr}/${srr}.sra 
    // rm -rf ${srr}
    // might need to modify vdb-validate to .sra* incase .sralite files come up, or modify vdb-config
    // the last loop essentially checks if each fastq is non empty / raises an error if any are empty

    stub:
    """
    touch ${srr}_1.fastq.gz ${srr}_2.fastq.gz ${srr}_3.fastq.gz
    """
}

   process RENAME {
       tag "${sample}"
       publishDir "${params.outdir}/rename_reports", mode: 'copy', pattern: '*.tsv'

       input:
       tuple val(sample), val(srrs), path(fastqs)

       output:
       tuple val(sample), path("renamed"), emit: fastq_dir
       path "${sample}_rename.tsv",        emit: report

       script:
       """
       rename10xFastq.py --sample ${sample} --srrs ${srrs.join(',')} \\
           --outdir renamed --report ${sample}_rename.tsv ${fastqs}
       """

       stub:
       """
       mkdir renamed
       touch renamed/${sample}_S1_L001_R1_001.fastq.gz renamed/${sample}_S1_L001_R2_001.fastq.gz
       touch ${sample}_rename.tsv
       """
   }

   process CELLRANGER_COUNT {

        tag "${sample}"

        publishDir "${params.outdir}/cellranger_metrics", mode: 'copy',
            pattern: "${sample}/outs/metrics_summary.csv",
            saveAs: { "${sample}_metricSummary.csv" }
        publishDir "${params.outdir}/cellranger_web", mode: 'copy',
            pattern: "${sample}/outs/web_summary.html",
            saveAs: { "${sample}_web_summary.html" }

        input:
        tuple val(sample), path(fastq_dir)
        path transcriptome

        output:
        tuple val(sample), path("${sample}/outs"), emit: outs
        path "${sample}/outs/metrics_summary.csv"
        path "${sample}/outs/web_summary.html"
        
        script:
        // written for Cell Ranger 7.x (BAM created by default).
        // Cell Ranger 8+: add  --create-bam=true (otherwise no BAM generated)
        """
        cellranger count \\
            --id=${sample} \\
            --transcriptome=${transcriptome} \\
            --fastqs=${fastq_dir} \\
            --sample=${sample} \\
            --localcores=${task.cpus} \\
            --localmem=${task.memory.toGiga() - 4} \\
            --nosecondary
        """
        // setting local mem to 124gb instead of 128 so 10x doesnt exceed job mem.
        // we rename using sample / gsm rather than srr's to be able to combine multiple srr's for same sample

        stub:
        """
        mkdir -p ${sample}/outs/filtered_feature_bc_matrix
        touch ${sample}/outs/possorted_genome_bam.bam ${sample}/outs/possorted_genome_bam.bam.bai
        touch ${sample}/outs/metrics_summary.csv ${sample}/outs/web_summary.html
        touch ${sample}/outs/filtered_feature_bc_matrix/barcodes.tsv.gz
        touch ${sample}/outs/filtered_feature_bc_matrix.h5
        """
    }

workflow {

    // read the sample, srr pairs (with optional extra args to introduce manual stops -- TODO)
    srrs = Channel.fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, row.srr) }

    srrs.view() // comment out after testing

    // download the srrs 
    DOWNLOAD(srrs)
    DOWNLOAD.out.view() // comment out after testing

    // group srs per sample 
    per_sample = DOWNLOAD.out.groupTuple()
        .map { sample, srr_list, files -> tuple(sample, srr_list, files.flatten()) }

    per_sample.view()

    // rename srrs per sample in the 10x output
    RENAME(per_sample)    
    RENAME.out.fastq_dir.view()

    // run aligner on renamed files    
    CELLRANGER_COUNT(RENAME.out.fastq_dir, file(params.transcriptome))
    CELLRANGER_COUNT.out.outs.view()

}
