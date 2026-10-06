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
    touch ${sample}/outs/molecule_info.h5
    """
}

process SPLIT_BAM {
    tag "${sample}"

    input:
    tuple val(sample), path(outs)

    output:
    tuple val(sample), path("split"),                  emit: split_dir
    tuple val(sample), path("mito_sorted.bam*"),    emit: mito_bam     // stays in work/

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

    # 3. sort by cell barcode (the split script requires this)
    samtools sort -@ ${task.cpus} -t ${params.bam_tag}:Z -o mito_cells_bc_sorted.bam mito_cells.bam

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
    touch split/CB_AAACCTGAGAAACCAT-1.bam split/CB_AAACCTGAGAAACCGC-1.bam
    touch split/CB_AAACCTGAGAAACCAT-1.bam.bai split/CB_AAACCTGAGAAACCGC-1.bam.bai
    touch mito_sorted.bam mito_sorted.bam.bai    
    """
    // touch ${sample}.mito_sorted.bam ${sample}.mito_sorted.bam.bai
}

process VARIANT_CALL {
    tag "${sample}"

    input:
    tuple val(sample), path(split_dir)
    path mito_fasta
    path mito_fai

    output:
    tuple val(sample), path("variants"), emit: variants

    script:
    // cellid = {barcode}_{sample}, e.g. AAACCTGAGAAACCAT-1_GSM6297378
    // consensus UMI calling happens inside
    // IF GSMS ARE DONOR-MULTIPLEXED THE BARCODES NEED TO BE MODIFIED DOWNSTREAM using a barcode-donor demultiplexing map -- we can add functionality for this later
    """
    mkdir variants

    call_cell() {
        bam=\$1
        fname=\$(basename "\$bam" .bam)     # e.g. CB_AAACCTGAGAAACCAT-1
        bc=\${fname#${params.bam_tag}_}     # AAACCTGAGAAACCAT-1   (adjust to the split script's real prefix)
        cellid="\${bc}_${sample}"

        mitoVariantCaller_UMI.py -bam_file_name "\$bam" \\
            -mito_file ${mito_fasta} -save_dir variants \\
            -cell_id "\$cellid" -sample_id ${sample} -donor_id ${sample} \\
            -min_base_qual ${params.min_base_qual} -min_map_qual ${params.min_map_qual} \\
            -flank ${params.flank} -min_depth ${params.min_depth} -min_hf ${params.min_hf} \\
            -mito_name ${params.mito_name} -umi_tag ${params.umi_tag}
    }
    export -f call_cell

    find -L ${split_dir} -name '*.bam' | parallel -j ${task.cpus} call_cell    
    """
    // might need to make the parallel variant call fault tolerant ?
    // --halt now,fail=1 --halt if 1 cell fails which is bad
    // find -L ${split_dir} -name '*.bam' | parallel -j ${task.cpus} --joblog variants/joblog.tsv call_cell

    stub:
    """
    mkdir variants
    touch variants/stub_cell.csv
    """
}

process VARIANT_CONCAT {
    tag "${sample}"
    publishDir "${params.outdir}/variants", mode: 'copy', saveAs: { fn -> file(fn).name }

    input:
    tuple val(sample), path(variants_dir)

    output:
    tuple val(sample), path("concat/*.pq", arity: '3'), emit: pqs_list

    script:
    // per-cell variant files → 3 per-sample parquet files
    """
    mkdir concat
    concatenator.py -inputDir ${variants_dir} -outputDir concat -saveName ${sample}
    """

    stub:
    """
    mkdir concat
    touch concat/${sample}_Depth.pq concat/${sample}_CoverageUnfiltered.pq concat/${sample}_VariantsUnfiltered.pq
    """
}

process CELLRANGER_AGGR {
    publishDir "${params.outdir}/cellranger_aggr", mode: 'copy',
        pattern: "aggr/outs/{web_summary.html,aggregation.csv}",
        saveAs: { fn -> file(fn).name }

    input:
    tuple val(samples), path(mol_h5s, stageAs: 'mol_??/molecule_info.h5')

    output:
    path "aggr/outs", emit: outs
    path "aggr/outs/web_summary.html"
    path "aggr/outs/aggregation.csv"

    script:
    // aggr.csv rows follow the sorted sample order, row N = barcode suffix -N
    // aggregation.csv (published) is the record of that mapping
    // replaced the aggr python script with a bash loop
    """
    echo "sample_id,molecule_h5" > aggr.csv
    samples=(${samples.join(' ')})
    mols=(${mol_h5s.join(' ')})
    for i in "\${!samples[@]}"; do
        echo "\${samples[\$i]},\$(readlink -f "\${mols[\$i]}")" >> aggr.csv
    done

    cellranger aggr \\
        --id=aggr \\
        --csv=aggr.csv \\
        --normalize=${params.cr_aggr_normalize} \\
        --localcores=${task.cpus} \\
        --localmem=${task.memory.toGiga() - 4} \\
        --nosecondary
    """

    stub:
    """
    mkdir -p aggr/outs/count
    touch aggr/outs/count/filtered_feature_bc_matrix.h5 aggr/outs/web_summary.html aggr/outs/aggregation.csv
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
    DOWNLOAD.out.subscribe { sample, srr, files ->
        log.info "[DOWNLOAD] ${sample}/${srr}: ${files.size()} fastq files"
    }
    
    // group srs per sample 

    // sort it to keep rename's input in order across different runs
    per_sample = DOWNLOAD.out
            .groupTuple()
            .map { sample, srr_list, files ->
                tuple(sample, srr_list.sort(), files.flatten().sort { it.name })
            }

    per_sample.view()

    // rename srrs per sample in the 10x output
    RENAME(per_sample)    
    RENAME.out.fastq_dir.subscribe { sample, dir -> log.info "[RENAME] ${sample} done" }

    // run aligner on renamed files    
    CELLRANGER_COUNT(RENAME.out.fastq_dir, file(params.transcriptome))
    CELLRANGER_COUNT.out.outs.subscribe { sample, outs -> log.info "[CELLRANGER_COUNT] ${sample} → ${outs}" }

    // split output bam files
    SPLIT_BAM(CELLRANGER_COUNT.out.outs)
    SPLIT_BAM.out.split_dir.subscribe { sample, split -> log.info "[SPLIT_BAM] ${sample} → ${split}" }

    // call per-cell variants 
    VARIANT_CALL(SPLIT_BAM.out.split_dir,file(params.genome_fasta),file("${params.genome_fasta}.fai"))
    VARIANT_CALL.out.variants.subscribe { sample, variants -> log.info "[VARIANT_CALL] ${sample} → ${variants}" }

    // concatenate per-cell variants
    VARIANT_CONCAT(VARIANT_CALL.out.variants)
    VARIANT_CONCAT.out.pqs_list.subscribe { sample, pqs_list -> log.info "[VARIANT_CONCAT] ${sample} → ${pqs_list}" }

    // aggregate GEX counts
    all_mol = CELLRANGER_COUNT.out.outs
        .map { sample, outs -> tuple(sample, outs.resolve('molecule_info.h5')) }
        .toSortedList { a, b -> a[0] <=> b[0] }

    CELLRANGER_AGGR(all_mol.map { l -> tuple(l*.get(0), l*.get(1)) })
    CELLRANGER_AGGR.out.outs.subscribe { it -> log.info "[CELLRANGER_AGGR] → ${it}" }

}
