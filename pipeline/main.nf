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

    publishDir "${params.outdir}/cellranger_metrics_per_sample", mode: 'copy',
        pattern: "**/*.{csv,html}",
        saveAs: { fn -> "${sample}_${file(fn).name}" }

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

process SPLIT_BAM {
    tag "${sample}"

    input:
    tuple val(sample), path(outs)

    output:
    tuple val(sample), path("split"),                  emit: split_dir
    tuple val(sample), path("${sample}.mito_sorted.bam*"),    emit: mito_bam     // stays in work/

    script:
    """
    # cell barcodes need to be unzipped for subsetbam to accept as input
    gunzip < ${outs}/filtered_feature_bc_matrix/barcodes.tsv.gz > barcodes.tsv

    # 1. extract mito reads, sort and index them
    samtools view -@ ${task.cpus} -b ${outs}/possorted_genome_bam.bam ${params.mito_name} > mito.bam
    samtools sort -@ ${task.cpus} -O bam -o mito_sorted.bam mito.bam
    samtools index mito_sorted.bam

    # 2. keep reads from called cells only (cells w valid 10x bc's)
    ${params.subsetbam_path} --bam mito_sorted.bam --bam-tag ${params.bam_tag} \\
        --cell-barcodes barcodes.tsv --cores ${task.cpus} --log-level info --out-bam mito_cells.bam
    samtools index mito_cells.bam

    # 3. sort by cell barcode (the split script requires this)
    samtools sort -@ ${task.cpus} -t ${params.bam_tag}:Z -o mito_cells_bc_sorted.bam mito_cells.bam
    samtools index mito_cells_bc_sorted.bam

    # 4. split to one BAM per cell, all stored in dir
    mkdir split
    splitBamScript.py mito_cells_bc_sorted.bam ${params.bam_tag} split

    # 5. index each cb file in parallel
    find split -name '*.bam' | parallel -j ${task.cpus} samtools index {}    

    # free space on ephemeral: only split/ is passed on
    # retain mito_sorted.bam and .bam.bai in work/
    rm -f mito.bam mito_cells.bam mito_cells_bc_sorted.bam
    """

    stub:
    """
    mkdir split
    touch split/CB-AAACCTGAGAAACCAT-1.bam split/CB-AAACCTGAGAAACCGC-1.bam
    touch ${sample}.mito_sorted.bam ${sample}.mito_sorted.bam.bai
    """
}

// variantCall() {

//     bam_file=$1
//     barcode_with_bam=$(basename $bam_file)
//     CB_barcode=${barcode_with_bam%$BAM_DEDUP_END}
//     cell_name=${CB_barcode:3:-2}-$RERUN

//     samtools index $bam_file

//     python3 $VARIANTCALLER -bam_file_name $bam_file \
//     -mito_file $REFLOC -save_dir $TEMP_VARIANT_SAVE \
//     -cell_id $cell_name -sample_id $SAMPLE_NAME \
//     -donor_id $DONOR_ID \
//     -min_base_qual $MIN_BASE_QUAL -min_map_qual $MIN_MAP_QUAL \
//     -flank $FLANK \
//     -min_depth $MIN_DEPTH \
//     -min_hf $MIN_HF -mito_name $MITO_NAME -umi_tag $BARCODE_TAG

// }

process VARIANT_CALL {
    tag "${sample}"

    input:
    tuple val(sample), path(split_dir)

    output:
    tuple val(sample), path("variants"), emit: variants

    script:
    """
    mkdir variants

    call_cell() {
        bam=\$1
        bc=\$(basename "\$bam" .bam)      # TODO: strip any prefix the split script adds
        mitoVariantCaller_UMI.py -bam_file_name "\$bam" \\
            -mito_file ${params.mito_fasta} -save_dir variants \\
            -cell_id "${sample}_\${bc}" -sample_id ${sample} -donor_id ${sample} \\
            -min_base_qual ${params.min_base_qual} -min_map_qual ${params.min_map_qual} \\
            -flank ${params.flank} -min_depth ${params.min_depth} -min_hf ${params.min_hf} \\
            -mito_name ${params.mito_name} -umi_tag ${params.umi_tag}
    }
    export -f call_cell

    find -L ${split_dir} -name '*.bam' | parallel -j ${task.cpus} --halt now,fail=1 call_cell
    """

    stub:
    """
    mkdir variants
    touch variants/stub_cell.tsv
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

    // split output bam files
    SPLIT_BAM(CELLRANGER_COUNT.out.outs)
    SPLIT_BAM.out.split_dir.view()
}
