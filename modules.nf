/* GATK4 Variant Calling Pipeline - Process Definitions
 * All processes for the containerized GATK4 pipeline.
 */

process trim {
    publishDir "${params.out}/trimmed", mode:'copy'
    container 'ghcr.io/usadellab/trimmomatic:v0.42'

    input:
    tuple val(pair_id), path(reads)

    output:
    tuple val(pair_id), path("${pair_id}_trimmed_1.fq.gz"), path("${pair_id}_trimmed_2.fq.gz")

    script:
    def avail_mem = task.memory ? "${Math.max(2, (task.memory.toGiga() * 0.5).toInteger())}g" : '4g'
    """
    java -Xmx${avail_mem} -jar /opt/trimmomatic/trimmomatic.jar \
      PE \
      -phred33 \
      -threads ${task.cpus} \
      ${reads[0]} \
      ${reads[1]} \
      ${pair_id}_trimmed_1.fq.gz \
      ${pair_id}.unpair_trimmed_1.fq.gz \
      ${pair_id}_trimmed_2.fq.gz \
      ${pair_id}.unpair_trimmed_2.fq.gz \
      ILLUMINACLIP:NexteraPE-PE.fa:2:30:10:8:true \
      LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:20
    """
}

process align {
    publishDir "${params.out}/aligned_reads", mode:'copy'
    container 'quay.io/biocontainers/bwa:0.7.17--h5bf99c6_8'

    input:
    tuple val(pair_id), path(read_1), path(read_2)

    output:
    tuple val(pair_id), path("${pair_id}_aligned_reads.sam")

    script:
    def readGroup = "@RG\\tID:${pair_id}\\tLB:${pair_id}\\tPL:${params.pl}\\tPM:${params.pm}\\tSM:${pair_id}"
    """
    bwa mem \
    -K 100000000 \
    -v 3 \
    -t ${task.cpus} \
    -Y \
    -R \"${readGroup}\" \
    ${params.ref} \
    $read_1 \
    $read_2 \
    > ${pair_id}_aligned_reads.sam
    """
}

process markDuplicatesSpark {
    tag "$pair_id"
    publishDir "${params.out}/dedup_sorted", mode:'copy'
    container 'broadinstitute/gatk:4.2.4.1'
   
    input:
    tuple val(pair_id), path(aligned_reads)

    output:
    tuple val(pair_id), val(1), path("${pair_id}_sorted_dedup.bam"), emit: sorted_dedup_bam
    tuple val(pair_id), path("${pair_id}_dedup_metrics.txt"), emit: dedup_metrics
    tuple val(pair_id), path("${pair_id}_sorted_dedup.bam"), path("${pair_id}_sorted_dedup.bam.bai"), emit: sorted_dedup_bam_bai

    script:
    def avail_mem = (task.memory.giga * 0.70).intValue()
    def spark_mem = (task.memory.giga * 0.60).intValue()
    def num_reducers = task.cpus * 8
    """
    LOCAL_TMP="\${TMPDIR:-/tmp}/gatk_${pair_id}_\$\$"
    mkdir -p "\${LOCAL_TMP}/spark_tmp"
     
    gatk --java-options "-Xmx${avail_mem}g -XX:+UseG1GC -XX:MaxGCPauseMillis=200 -Djava.io.tmpdir=\${LOCAL_TMP}/spark_tmp" \\
      MarkDuplicatesSpark \\
      -I ${aligned_reads} \\
      -M ${pair_id}_dedup_metrics.txt \\
      -O ${pair_id}_sorted_dedup.bam \\
      --tmp-dir "\${LOCAL_TMP}/spark_tmp" \\
      --output-shard-tmp-dir "\${LOCAL_TMP}/shard_tmp" \\
      --num-reducers ${num_reducers} \\
      --bam-partition-size 134217728 \\
      -- \\
      --spark-master 'local[${task.cpus}]' \\
      --conf 'spark.memory.fraction=0.5' \\
      --conf 'spark.driver.memory=${spark_mem}g' \\
      --conf "spark.local.dir=\${LOCAL_TMP}/spark_tmp" \\
      --conf 'spark.network.timeout=600s' \\
      --conf 'spark.executor.heartbeatInterval=60s'
    """
}

process downsample_bam {
    publishDir "${params.out}/downsampled_bam", mode:'copy'
    container 'quay.io/biocontainers/jvarkit:20201119--1'

    input:
    tuple val(pair_id), path(bam), path(bam_index)

    output:
    tuple path("${pair_id}_downsampled.cram"), path("${pair_id}_downsampled.cram.crai")

    when:
    params.do_jbrowse

    script:
    """
    mkdir -p tmp
    java -Xmx\${SLURM_MEM_PER_NODE:-4096}M -jar /usr/local/share/jvarkit/sortsamrefname.jar \
        --bamcompression 0 \
        --tmpDir tmp \
        --samoutputformat BAM \
        ${bam} | \
    java -Xmx\${SLURM_MEM_PER_NODE:-4096}M -jar /usr/local/share/jvarkit/biostar84452.jar \
        --bamcompression 0 \
        -n 75 \
        --samoutputformat BAM | \
    samtools sort \
        -l 0 \
        --threads \${SLURM_CPUS_PER_TASK:-1} \
        -T tmp \
        --output-fmt BAM | \
    samtools view \
        --threads \${SLURM_CPUS_PER_TASK:-1} \
        --reference ${params.ref} \
        -C \
        -o ${pair_id}_downsampled.cram \
        --write-index
    """
}

process qualimap {
    container 'quay.io/biocontainers/qualimap:2.2.2d--1'

    input:
    tuple val(pair_id), path(bam), path(bam_index)

    output:
    path('*')

    script:
    def avail_mem = (task.memory.giga * 0.85).intValue()
    """
    qualimap BamQC -bam ${bam} \\
      -outdir ${pair_id} \\
      -outformat HTML \\
      -nt ${task.cpus} \\
      --java-mem-size=${avail_mem}G
    """
}

process getMetrics {
    publishDir "${params.out}/metrics", mode:'copy'
    container 'broadinstitute/gatk:4.2.4.1'

    input:
    tuple val(pair_id), val(round), path(sorted_dedup_reads)

    output:
    //tuple val(pair_id), path("${pair_id}_alignment_metrics.txt"), path("${pair_id}_insert_metrics.txt"), path("${pair_id}_insert_size_histogram.pdf"), path("${pair_id}_depth_out.txt")
    tuple val(pair_id), path("${pair_id}_alignment_metrics.txt"), path("${pair_id}_insert_metrics.txt"), path("${pair_id}_insert_size_histogram.pdf")

    script:
    def avail_mem = (task.memory.giga * 0.4).intValue()
    """
    LOCAL_TMP="\${TMPDIR:-tmp}"
    mkdir -p "\${LOCAL_TMP}"

    gatk --java-options "-Xmx${avail_mem}g -Djava.io.tmpdir=\${LOCAL_TMP}" \
        CollectAlignmentSummaryMetrics \
        -R ${params.ref} \
        -I ${sorted_dedup_reads} \
        -O ${pair_id}_alignment_metrics.txt &

    gatk --java-options "-Xmx${avail_mem}g -Djava.io.tmpdir=\${LOCAL_TMP}" \
        CollectInsertSizeMetrics \
        -I ${sorted_dedup_reads} \
        -O ${pair_id}_insert_metrics.txt \
        -H ${pair_id}_insert_size_histogram.pdf &

    wait
    """
}

process haplotypeCaller {
    tag "${pair_id}_r${round}"
    container 'broadinstitute/gatk:4.2.4.1'

    input:
    tuple val(pair_id), val(round), path(input_bam)

    output:
    tuple val(pair_id), val(round), path("${pair_id}_raw_variants_${round}.vcf"), emit: raw_variants
    tuple val(hc_bamout_pair_id), path("${pair_id}_hc_bamout_${round}.bam"), path("${pair_id}_hc_bamout_${round}.bai"), emit: hc_bam

    script:
    hc_bamout_pair_id = pair_id + "_hc_bamout"
    def avail_mem  = (task.memory.giga * 0.75).intValue()
    """
    LOCAL_TMP="\${TMPDIR:-tmp}/hc_${pair_id}_${round}_\$\$"
    mkdir -p "\${LOCAL_TMP}"
    
    gatk --java-options "-Xmx${avail_mem}g -Djava.io.tmpdir=\${LOCAL_TMP}" \
      HaplotypeCaller  $params.hc_config \
      -R ${params.ref} \
      -I $input_bam \
      -bamout ${pair_id}_hc_bamout_${round}.bam \
      --native-pair-hmm-threads ${task.cpus} \
      -O ${pair_id}_raw_variants_${round}.vcf
    """
}

process selectVariants {
    container 'broadinstitute/gatk:4.2.4.1'

    input:
    tuple val(pair_id), val(round), path(raw_variants)

    output:
    tuple val(pair_id), val(round), path("${pair_id}_raw_snps_${round}.vcf"), emit: raw_snps
    tuple val(pair_id), val(round), path("${pair_id}_raw_indels_${round}.vcf"), emit: raw_indels

    script:
    """
    gatk SelectVariants \
    -R ${params.ref} \
    -V $raw_variants \
    -select-type SNP \
    -O ${pair_id}_raw_snps_${round}.vcf

    gatk SelectVariants \
        -R ${params.ref} \
        -V $raw_variants \
        -select-type INDEL \
        -O ${pair_id}_raw_indels_${round}.vcf
    """
}

process filterSnps {
    publishDir "${params.out}/filtered_snps", mode:'copy'
    container 'broadinstitute/gatk:4.2.4.1'

    input:
    tuple val(pair_id), val(round), path(raw_snps)

    output:
    tuple val(pair_id), val(round), path("${pair_id}_filtered_snps_${round}.vcf"), path("${pair_id}_filtered_snps_${round}.vcf.idx")

    script:
    """
    gatk VariantFiltration \
    -R ${params.ref} \
    -V $raw_snps \
    -O ${pair_id}_filtered_snps_${round}.vcf \
    -filter-name "QD_filter" -filter "QD < 2.0" \
    -filter-name "FS_filter" -filter "FS > 60.0" \
    -filter-name "MQ_filter" -filter "MQ < 40.0" \
    -filter-name "SOR_filter" -filter "SOR > 4.0" \
    -filter-name "MQRankSum_filter" -filter "MQRankSum < -12.5" \
    -filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -8.0"
    """
}

process filterIndels {
    publishDir "${params.out}/filtered_indels", mode:'copy'
    container 'broadinstitute/gatk:4.2.4.1'

    input:
    tuple val(pair_id), val(round), path(raw_indels)

    output:
    tuple val(pair_id), val(round), path("${pair_id}_filtered_indels_${round}.vcf"), path("${pair_id}_filtered_indels_${round}.vcf.idx"), emit: filtered_indels
    path("${pair_id}_filtered_indels_${round}.vcf"), emit: filtered_indels_vcf

    script:
    """
    gatk VariantFiltration \
        -R ${params.ref} \
        -V $raw_indels \
        -O ${pair_id}_filtered_indels_${round}.vcf \
    -filter-name "QD_filter" -filter "QD < 2.0" \
    -filter-name "FS_filter" -filter "FS > 200.0" \
    -filter-name "SOR_filter" -filter "SOR > 10.0"
    """
}

process bqsr {
    publishDir "${params.out}/bqsr", mode:'copy'
    container 'broadinstitute/gatk:4.2.4.1'

    input:
    tuple val(pair_id), val(round), path(input_bam), val(round2), path(filtered_snps), path(filtered_snps_index), val(round3), path(filtered_indels), path(filtered_indels_index)

    output:
    tuple val(pair_id), path("${pair_id}_recal_data.table"), path("${pair_id}_post_recal_data.table"), emit: recal_tables
    tuple val(pair_id), val(new_round), path("${pair_id}_recal.bam"), emit: recalibrated_bam

    script:
    new_round = round + 1
    """
    echo "New Round: " $new_round
    gatk SelectVariants \
    --exclude-filtered \
    -V $filtered_snps \
    -O ${pair_id}_bqsr_snps.vcf

    gatk SelectVariants \
        --exclude-filtered \
        -V $filtered_indels \
        -O ${pair_id}_bqsr_indels.vcf

    gatk BaseRecalibrator \
    -R ${params.ref} \
    -I $input_bam \
    --known-sites ${pair_id}_bqsr_snps.vcf \
    --known-sites ${pair_id}_bqsr_indels.vcf \
    -O ${pair_id}_recal_data.table

    gatk ApplyBQSR \
        -R ${params.ref} \
        -I $input_bam \
        -bqsr ${pair_id}_recal_data.table \
        -O ${pair_id}_recal.bam

    gatk BaseRecalibrator \
        -R ${params.ref} \
    -I ${pair_id}_recal.bam \
        --known-sites ${pair_id}_bqsr_snps.vcf \
    --known-sites ${pair_id}_bqsr_indels.vcf \
    -O ${pair_id}_post_recal_data.table
    """
}

process analyzeCovariates {
    publishDir "${params.out}/bqsr", mode:'copy'
    container 'broadinstitute/gatk:4.2.4.1'

    input:
    tuple val(pair_id), path(recal_table), path(post_recal_table)

    output:
    tuple val(pair_id), path("${pair_id}_recalibration_plots.pdf")

    script:
    """
    mkdir -p tmp
    gatk AnalyzeCovariates \
    --tmp-dir tmp \
    -before $recal_table \
    -after $post_recal_table \
    -plots ${pair_id}_recalibration_plots.pdf
    """
}

process make_bw {
    publishDir "${params.out}/bigwig", mode:'copy'
    container 'quay.io/biocontainers/deeptools:3.5.0--py_0'

    input:
    tuple val(id), path(bam), path(bam_index)

    output:
    path("${id}_coverage.bam.bw")

    when:
    bam.getName() != "${id}_1.bam"

    script:
    """
    bamCoverage \
        -p max  \
        --bam $bam \
        -o ${id}_coverage.bam.bw \
        --binSize 1 \
        --ignoreDuplicates \
        --minMappingQuality 20
    """
}

process snpEff {
    publishDir "${params.out}/snpeff", mode:'copy'
    container 'quay.io/biocontainers/snpeff:4.3.1k--0'

    input:
    tuple val(pair_id), val(round), path(filtered_snps), path(filtered_snps_index)

    output:
    path('*'), emit: all
    path("${pair_id}_filtered_snps.ann.vcf"), emit: ann_vcf
    path("${pair_id}.csv"), emit: csv

    when:
    false

    script:
    """
    snpEff -v \
    -dataDir $params.snpeff_data \
    $params.snpeff_db \
    -csvStats ${pair_id}.csv \
    $filtered_snps > ${pair_id}_filtered_snps.ann.vcf
    """
}

process bzip_tabix_vcf {
    container 'quay.io/biocontainers/htslib:1.19.1--h81da01d_1'

    input:
    path(vcf)

    output:
    path("*.vcf.gz*")

    when:
    !vcf.getName().endsWith("indels_1.vcf")

    script:
    """
    bgzip -c ${vcf} > ${vcf}.gz
    tabix -p vcf ${vcf}.gz
    """
}

process qc {
    input:
    //tuple val(pair_id), path("${pair_id}_dedup_metrics.txt"), path("${pair_id}_alignment_metrics.txt"), path("${pair_id}_insert_metrics.txt"), path("${pair_id}_insert_size_histogram.pdf"), path("${pair_id}_depth_out.txt"), val(round_1), path("${pair_id}_filtered_snps_1.vcf"), path("${pair_id}_filtered_snps_1.vcf.idx"), val(round_2), path("${pair_id}_filtered_snps_2.vcf"), path("${pair_id}_filtered_snps_2.vcf.idx")
    tuple val(pair_id), path("${pair_id}_dedup_metrics.txt"), path("${pair_id}_alignment_metrics.txt"), path("${pair_id}_insert_metrics.txt"), path("${pair_id}_insert_size_histogram.pdf"), val(round_1), path("${pair_id}_filtered_snps_1.vcf"), path("${pair_id}_filtered_snps_1.vcf.idx"), val(round_2), path("${pair_id}_filtered_snps_2.vcf"), path("${pair_id}_filtered_snps_2.vcf.idx")

    output:
    path("${pair_id}_report.csv"), emit: report
    val(pair_id), emit: pair_id

    script:
    """
    parse_metrics.sh ${pair_id} > ${pair_id}_report.csv
    """
}

process bcftools_stats {
    container 'quay.io/biocontainers/bcftools:1.11--h7c999a4_0'

    input:
    tuple val(pair_id), val(round), path(vcf), path(vcf_index)

    output:
    path("${pair_id}_vcf_stats.vchk")

    script:
    """
    bcftools stats $vcf > ${pair_id}_vcf_stats.vchk
    """
}

process multiqc {
    publishDir "${params.out}/reports", mode:'copy'
    container 'quay.io/biocontainers/multiqc:1.9--pyh9f0ad1d_0'

    input:
    path(snpeff_csv)
    path(bcftools_stats)
    path('*')
    path('*')

    output:
    path("*.html")

    script:
    """
    for f in \$(ls *metrics.txt);do sed -i 's/_sorted_dedup//g' \$f; done
    for f in \$(ls */genome_results.txt);do sed -i 's/_sorted_dedup//g' \$f; done
    for f in \$(ls *.vchk);do sed -i 's/_filtered_snps_2//g' \$f; done
    for f in \$(ls *_snpeff_stats.csv);do sed -i 's/_snpeff_stats//g' \$f; done

    # make the config file for multiqc
    echo "remove_sections:" > multiqc_conf.yml
    echo "    - bcftools-stats_indel_plot" >> multiqc_conf.yml
    echo "    - qualimap-insert-size-histogram" >> multiqc_conf.yml
    echo "    - bcftools-stats_indel_plot" >> multiqc_conf.yml

    multiqc -f -c multiqc_conf.yml --ignore *.run .
    sed -i 's/>Bcftools</>VCF Stats</g' multiqc_report.html
    """
}

process jbrowse {
    input:
    path('*')
    path('*')
    path('*')
    path(pair_id_list)

    when:
    params.do_jbrowse

    script:
    """
    cgsb_upload2jbrowse \
        -p $params.jbrowse_pi \
        -d $params.dataset_name \
        -s $pair_id_list \
        -f . \
        ${params.ref} \
        $params.gff
    """
}
