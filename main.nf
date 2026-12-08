/* GATK4 Variant Calling Pipeline
 * Usage: nextflow run /path/to/main.nf
 *
 * Author: Mohammed Khalfan < mkhalfan@nyu.edu >
 * NYU Center for Genetics and System Biology 2020
 * Containerized Version - DSL2
 */

// Setting some defaults here,
// can be overridden in config or via command line
params.out = "${params.outdir}/out"
params.tmpdir = "${params.outdir}/gatk_temp"
params.snpeff_data = "${params.outdir}/snpeff_data"

// Include all processes from modules.nf
// Processes that run for both rounds are aliased with _1 and _2 suffixes
include { trim } from './modules'
include { align } from './modules'
include { markDuplicatesSpark } from './modules'
include { downsample_bam } from './modules'
include { qualimap } from './modules'
include { getMetrics } from './modules'
include { haplotypeCaller as haplotypeCaller_1 } from './modules'
include { haplotypeCaller as haplotypeCaller_2 } from './modules'
include { selectVariants as selectVariants_1 } from './modules'
include { selectVariants as selectVariants_2 } from './modules'
include { filterSnps as filterSnps_1 } from './modules'
include { filterSnps as filterSnps_2 } from './modules'
include { filterIndels as filterIndels_1 } from './modules'
include { filterIndels as filterIndels_2 } from './modules'
include { bqsr } from './modules'
include { analyzeCovariates } from './modules'
include { make_bw } from './modules'
include { snpEff } from './modules'
include { bzip_tabix_vcf } from './modules'
include { qc } from './modules'
include { bcftools_stats } from './modules'
include { multiqc } from './modules'
include { jbrowse } from './modules'

workflow {

    // Print some stuff here
    println "reads: $params.reads"
    println "ref: $params.ref"
    println "output: $params.out"
    println "gatk temp dir: $params.tmpdir"
    println "snpeff db: $params.snpeff_db"
    println "snpeff data: $params.snpeff_data"

    /* Prepare the fastq read pairs for input.
     * This is custom for NYU CGSB sequence data file naming format
     */
    read_pairs_ch = channel
        .fromFilePairs( params.reads, size: 2, checkIfExists: true ) { f ->
            def m = java.util.regex.Pattern
                .compile(/^.+?_n0[12]_(.+)\.fastq\.gz$/)
                .matcher(f.name)
            if( !m.matches() )
                throw new IllegalArgumentException("Unexpected filename: ${f.name}")
            m.group(1)
        }
        .ifEmpty { error "Cannot find any reads matching: ${params.reads}" }

    // Trim
    trimmed_ch = trim(read_pairs_ch)

    // Align
    aligned_reads_ch = align(trimmed_ch)

    // Mark Duplicates
    markDuplicatesSpark(aligned_reads_ch)

    // Downsample BAM (conditional on params.do_jbrowse)
    downsample_bam(markDuplicatesSpark.out.sorted_dedup_bam_bai)

    // Qualimap
    qualimap(markDuplicatesSpark.out.sorted_dedup_bam_bai)

    // Get Metrics
    getMetrics(markDuplicatesSpark.out.sorted_dedup_bam)

    // ========================================================================
    // ROUND 1: Variant calling on initial sorted/dedup BAMs
    // ========================================================================
    haplotypeCaller_1(markDuplicatesSpark.out.sorted_dedup_bam)
    selectVariants_1(haplotypeCaller_1.out.raw_variants)
    filterSnps_1(selectVariants_1.out.raw_snps)
    filterIndels_1(selectVariants_1.out.raw_indels)

    // ========================================================================
    // BQSR: recalibrate using round-1 filtered variants
    // Original: bam_for_bqsr.join(filtered_snps_for_recal).join(filtered_indels_for_recal)
    // ========================================================================
    bqsr_input_ch = markDuplicatesSpark.out.sorted_dedup_bam
        .join(filterSnps_1.out)
        .join(filterIndels_1.out.filtered_indels)

    bqsr(bqsr_input_ch)

    // Analyze Covariates
    analyzeCovariates(bqsr.out.recal_tables)

    // ========================================================================
    // ROUND 2: Variant calling on recalibrated BAMs
    // ========================================================================
    haplotypeCaller_2(bqsr.out.recalibrated_bam)
    selectVariants_2(haplotypeCaller_2.out.raw_variants)
    filterSnps_2(selectVariants_2.out.raw_snps)
    filterIndels_2(selectVariants_2.out.raw_indels)

    // ========================================================================
    // Downstream analyses
    // ========================================================================

    // snpEff: annotate round-2 filtered SNPs
    // Original: filtered_snps_for_snpeff (from filtered_snps_ch_2 filtered by round==2)
    snpEff(filterSnps_2.out)

    // bzip/tabix VCF: mix ALL filtered_indels vcf (both rounds) with snpEff annotated vcf
    // Original: filtered_indels_bzip_tabix_vcf_ch.mix(snpeff_bzip_tabix_vcf)
    // filtered_indels_bzip_tabix_vcf_ch receives from both rounds (no round filter applied)
    bzip_tabix_vcf(
        filterIndels_1.out.filtered_indels_vcf
            .mix(filterIndels_2.out.filtered_indels_vcf)
            .mix(snpEff.out.ann_vcf)
    )

    // bcftools stats: on round-2 filtered SNPs
    // Original: bcftools_stats_ch (from filtered_snps_ch_2 filtered by round==2)
    bcftools_stats(filterSnps_2.out)

    // BigWig: mix full_bam_bw (from markDuplicates) with hc_bam_bw (from BOTH rounds of HC)
    // Original: full_bam_bw_ch.mix(hc_bam_bw_ch)
    make_bw(
        markDuplicatesSpark.out.sorted_dedup_bam_bai
            .mix(haplotypeCaller_1.out.hc_bam)
            .mix(haplotypeCaller_2.out.hc_bam)
    )

    // ========================================================================
    // QC: join dedup_metrics + metrics + round1 snps + round2 snps
    // Original: dedup_qc_ch.join(metrics_qc_ch).join(snps_1_qc_ch).join(snps_2_qc_ch)
    // ========================================================================
    qc_input_ch = markDuplicatesSpark.out.dedup_metrics
        .join(getMetrics.out)
        .join(filterSnps_1.out)
        .join(filterSnps_2.out)

    qc(qc_input_ch)

    // MultiQC
    // Original: multiqc_snpeff_csv_ch.collect(), multiqc_bcftools_stats_ch.collect(),
    //           multiqc_qualimap_ch.collect(), metrics_multiqc_ch.collect()
    multiqc(
        snpEff.out.csv.collect(),
        bcftools_stats.out.collect(),
        qualimap.out.collect(),
        getMetrics.out.collect()
    )

    // Collect QC reports into combined file
    // Original: qc_output.collectFile(name: "${workflow.runName}_report.csv", keepHeader: true, storeDir: "${params.out}/reports")
    qc.out.report.collectFile(name: "${workflow.runName}_report.csv", keepHeader: true, storeDir: "${params.out}/reports")

    // Collect sample IDs into file
    // Original: pair_id_ch.collectFile(storeDir: "${params.out}/reports") { item -> ["sample_ids.txt", item + '\n'] }.tap{pair_id_list_ch}
    pair_id_list_ch = qc.out.pair_id.collectFile(storeDir: "${params.out}/reports") { item ->
        [ "sample_ids.txt", item + '\n' ]
    }

    // JBrowse (conditional on params.do_jbrowse)
    // Original: jbrowse_vcf_ch.collect(), jbrowse_bam_ch.collect(), bw_out_ch.collect(), pair_id_list_ch
    jbrowse(
        bzip_tabix_vcf.out.collect(),
        downsample_bam.out.collect(),
        make_bw.out.collect(),
        pair_id_list_ch
    )
}
