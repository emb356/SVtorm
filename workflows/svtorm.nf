#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                                                                        IMPORT PLUGINS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { paramsSummaryMap                                                              } from 'plugin/nf-schema'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                                                                        IMPORT MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { DELLY                                                                         } from '../modules/local/delly/main'
include { MANTA                                                                         } from '../modules/local/manta/main'
include { SVABA                                                                         } from '../modules/local/svaba/main'
include { CROSSV                                                                        } from '../modules/local/crossv/main'
include { DRAWSV                                                                        } from '../modules/local/drawsv/main'
include { GRIDSS                                                                        } from '../modules/local/gridss/main'
include { SVSOMF                                                                        } from '../modules/local/svsomf/main'
include { MULTIQC                                                                       } from '../modules/nf-core/multiqc/main'
include { RECALL_SV                                                                     } from '../modules/local/recallsv/main'
include { BAM_PAIRED                                                                    } from '../modules/local/bampaired/main'
include { IANNOTATESV                                                                   } from '../modules/local/iannotatesv/main'
include { SURVIVOR_MERGE                                                                } from '../modules/local/survivor/merge/main'
include { SURVIVOR_STATS                                                                } from '../modules/local/survivor/stats/main'
include { SURVIVOR_FILTER                                                               } from '../modules/local/survivor/filter/main'
include { SERACARE_CHECKUP                                                              } from '../modules/local/seracare/checkup/main'
include { GATK4_BEDTOINTERVALLIST                                                       } from '../modules/local/gatk4/bedtointervallist/main'
include { PICARD_COLLECTMULTIPLEMETRICS                                                 } from '../modules/nf-core/picard/collectmultiplemetrics/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                                                                     IMPORT SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { paramsSummaryMultiqc                                                          } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML                                                        } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText                                                        } from '../subworkflows/local/utils_nfcore_svtorm_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                                                                    CREATE CUSTOM CHANNELS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

ch_fai                                          = Channel.fromPath(params.fai).map                              { it -> [[id:it.Name], it] }.collect()
ch_dict                                         = Channel.fromPath(params.dict).map                             { it -> [[id:it.Name], it] }.collect()
ch_fasta                                        = Channel.fromPath(params.fasta).map                            { it -> [[id:it.Name], it] }.collect()
ch_known_sites                                  = Channel.fromPath(params.known_sites).map                      { it -> [[id:it.Name], it] }.collect()
ch_targets_bed                                  = Channel.fromPath(params.intervals_bed_gunzip).map             { it -> [[id:it.Name], it] }.collect()
ch_known_sites_tbi                              = Channel.fromPath(params.known_sites_tbi).map                  { it -> [[id:it.Name], it] }.collect()
ch_targets_bed_tbi                              = Channel.fromPath(params.intervals_bed_gunzip_index).map       { it -> [[id:it.Name], it] }.collect()

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                                                                      RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow SVTORM {

    take:
    ch_samplesheet // channel: samplesheet read in from --input

    main:
    ch_versions = Channel.empty()
    ch_multiqc_files = Channel.empty()

   //
    // MODULE: Determine BAM pairedness for fastq conversion
    //
    BAM_PAIRED(ch_samplesheet)
    ch_versions = ch_versions.mix(BAM_PAIRED.out.versions)
    ch_bam_with_pairedness = BAM_PAIRED.out.bam_bai_issingleend.map { meta, bam, bai, single_end ->
        meta["single_end"] = single_end.text.trim().toBoolean()
        [meta, bam, bai]
    }

    //
    // Extract bed files (prior) from samplesheet for CROSSV
    //
    ch_bed_files = ch_samplesheet
        .map { meta, files ->
            def bed_path = meta.containsKey('prior') ? meta.prior : null
            if (bed_path) {
                try {
                    def bed_file = file(bed_path.toString())
                    [meta.patient, bed_file]
                } catch (Exception e) {
                    log.warn "WARNING: Could not create file object from bed path: ${bed_path} - ${e.message}"
                    [meta.patient, null]
                }
            } else {
                [meta.patient, null]
            }
        }
        .filter { patient, bed_file -> bed_file != null }
        .unique()
        .set { ch_bed_files_checked }

    //
    // MODULE: Run Picard Collect Multiple Metrics
    //
    PICARD_COLLECTMULTIPLEMETRICS(ch_bam_with_pairedness, ch_fasta, ch_fai)
    ch_versions = ch_versions.mix(PICARD_COLLECTMULTIPLEMETRICS.out.versions)
    ch_multiqc_files  = ch_multiqc_files.mix(PICARD_COLLECTMULTIPLEMETRICS.out.metrics.collect{it[1]}.ifEmpty([]))

    //
    // Pair tumour samples with normal samples by patient meta key if only tumour use backup normal
    //
    def control_normal_bam = file(params.normal_uncollapsed_bam)
    def control_normal_bai = file(params.normal_uncollapsed_bai)

    def parseSampleSuffix  = { patient, sampleId ->
        def s = sampleId.toString()
        def id = s.tokenize('-')[1]
        def n = id.replaceAll(/\D/, '')
        def patientSample = "${patient}_${n}"
        return patientSample
        throw new IllegalArgumentException("Cannot parse sample suffix from: ${sampleId}")
    }

    def chooseNormalForTumour = { tSuffix, normalEntries ->
        def exact = normalEntries.find { it[0] == tSuffix }
        if (exact) {
            return exact[1]
        }
        def candidates = normalEntries.findAll { it[0] <= tSuffix }
        if (candidates.isEmpty()) {
            return null
        }
        return candidates.max { it[0] }[1]
    }
    ch_bam_pairs = ch_bam_with_pairedness
        .map { meta, bam, bai -> [meta.patient, meta, bam, bai] }
        .groupTuple(by: 0)
        .map { patient, meta_list, bam_list, bai_list ->
            def samples = []
            meta_list.eachWithIndex { meta, i ->
                samples << [meta, bam_list[i], bai_list[i]]
            }
            def tumours = samples.findAll { it[0].tumour == true }
            def normalEntries = samples
                .findAll { it[0].tumour == false }
                .collect { sample -> [parseSampleSuffix(sample[0].patient, sample[0].id), sample] }
            def pairs = []
            tumours.sort { parseSampleSuffix(it[0].patient, it[0].id) }.each { tumour ->
                def meta_t  = tumour[0]
                def tSuffix = parseSampleSuffix(meta_t.patient, meta_t.id)
                def normal  = chooseNormalForTumour(tSuffix, normalEntries)

                if (normal) {
                    pairs << [meta_t, tumour[1], tumour[2], normal[1], normal[2]]
                } else if (meta_t.matched == false) {
                    pairs << [meta_t, tumour[1], tumour[2], control_normal_bam, control_normal_bai]
                }
            }
            pairs
        }
        .flatMap { it }
    ch_bam_pairs_by_sample = ch_bam_pairs
        .map { meta, bam_t, bai_t, bam_n, bai_n -> tuple(meta.id, meta, bam_t, bai_t, bam_n, bai_n) }

    //
    // MODULE: Run Delly Call
    //
    DELLY(ch_bam_pairs, ch_fasta, ch_fai, params.exclude_bed)
    ch_versions = ch_versions.mix(DELLY.out.versions)
    ch_delly_vcf = DELLY.out.vcf
    ch_delly_vcf = ch_delly_vcf.map { meta, vcf -> tuple(meta.id, meta, vcf) }

    //
    // MODULE: Run Gridds (Extract overlapping fragments & calling)
    //
    GRIDSS(ch_bam_pairs, ch_fai, ch_fasta, params.intervals, params.blocklist_bed, params.bwa, params.kraken2db)
    ch_versions = ch_versions.mix(GRIDSS.out.versions)
    ch_gridss_vcf = GRIDSS.out.vcf
    ch_gridss_vcf = ch_gridss_vcf.map { meta, vcf -> tuple(meta.id, meta, vcf) }

    //
    // MODULE: Run Manta in Somatic Mode
    //
    MANTA(ch_bam_pairs, ch_targets_bed, ch_targets_bed_tbi, ch_fasta, ch_fai, [])
    ch_multiqc_files  = ch_multiqc_files.mix(MANTA.out.metrics_tsv.collect{it[1]}.ifEmpty([]))
    ch_multiqc_files  = ch_multiqc_files.mix(MANTA.out.metrics_txt.collect{it[1]}.ifEmpty([]))
    ch_versions = ch_versions.mix(MANTA.out.versions)
    ch_manta_vcf = MANTA.out.vcf
    ch_manta_vcf = ch_manta_vcf.map { meta, vcf -> tuple(meta.id, meta, vcf) }

    //
    // MODULE: Run SvABA Note: version 1.2.0
    //
    SVABA(ch_bam_pairs, ch_fasta, ch_fai, params.known_sites_tbi, params.known_sites, params.intervals, params.bwa)
    ch_versions = ch_versions.mix(SVABA.out.versions)
    ch_svaba_vcf = SVABA.out.vcf
    ch_svaba_vcf = ch_svaba_vcf.map { meta, vcf -> tuple(meta.id, meta, vcf) }

    //
    // Combine the vcf by sample
    //
    ch_vcf_merged = ch_delly_vcf
        .join(ch_gridss_vcf)
        .join(ch_manta_vcf)
        .join(ch_svaba_vcf)
        .map { sample_id, meta_delly, delly_vcf, meta_gridss, gridss_vcf, meta_manta, manta_vcf, meta_svaba, svaba_vcf ->
            tuple(
                meta_delly, 
                meta_delly,  delly_vcf,
                meta_gridss, gridss_vcf,
                meta_manta,  manta_vcf,
                meta_svaba,  svaba_vcf
            )
        }
    
    //
    // MODULE: Run Survivor to merge Unfiltered VCFs
    //
    SURVIVOR_MERGE(ch_vcf_merged, params.chromosomes, 1000, 2, 1, 1, 0, params.sv_length_merge)
    ch_versions = ch_versions.mix(SURVIVOR_MERGE.out.versions)
    ch_merged_bed = SURVIVOR_MERGE.out.bed
    ch_merged_vcf = SURVIVOR_MERGE.out.vcf

    //
    // MODULE: Run GATK4 to Convert BED into Interval List
    //
    GATK4_BEDTOINTERVALLIST(ch_merged_bed, ch_dict)
    ch_versions = ch_versions.mix(GATK4_BEDTOINTERVALLIST.out.versions)
    ch_merged_int_list = GATK4_BEDTOINTERVALLIST.out.interval_list
    ch_merged_int_list = ch_merged_int_list.map { meta, interval_list -> tuple(meta.id, meta, interval_list) }

    //
    // Join interval lists with BAM pairs based by sample
    //
    ch_recall_input = ch_bam_pairs_by_sample
        .join(ch_merged_int_list)
        .map { sample_id, meta_b, bam_t, bai_t, bam_n, bai_n, meta_i, interval_list ->
            tuple(
                meta_b, 
                meta_b, bam_t, bai_t, 
                meta_b, bam_n, bai_n, 
                meta_i, interval_list
            )
        }

    //
    // MODULE: Run Gridds in ReCall mode
    //
    RECALL_SV(ch_recall_input, ch_fasta, ch_fai, ch_known_sites, ch_known_sites_tbi, params.blocklist_bed, params.bwa, params.kraken2db, params.pon_directory, params.refflat, params.intervals)
    ch_versions = ch_versions.mix(RECALL_SV.out.versions)
    ch_prefilter_vcf = RECALL_SV.out.vcf

    //
    // MODULE: Run SV Somatic Filter
    //
    SVSOMF(ch_prefilter_vcf, ch_fasta, ch_fai, params.pon_directory)
    ch_versions = ch_versions.mix(SVSOMF.out.versions)
    ch_recall_vcf = SVSOMF.out.vcf
    ch_recall_vcf = ch_recall_vcf.map { meta, vcf -> tuple(meta.id, meta, vcf) }

    //
    // MODULE: Run Survivor to filter Unfiltered VCFs
    //
    ch_survivor_filter_input = ch_delly_vcf
        .join(ch_gridss_vcf)
        .join(ch_manta_vcf)
        .join(ch_recall_vcf)
        .join(ch_svaba_vcf)
        .map { sample_id, meta_delly, delly_vcf, meta_gridss, gridss_vcf, meta_manta, manta_vcf, meta_recall, recall_vcf, meta_svaba, svaba_vcf ->
            tuple(
                meta_delly, 
                meta_delly , delly_vcf,
                meta_gridss, gridss_vcf,
                meta_manta , manta_vcf,
                meta_recall, recall_vcf,
                meta_svaba , svaba_vcf
            )
        }
    SURVIVOR_FILTER(ch_survivor_filter_input, 1000, 3, 0, 0, 0, params.sv_length_filter, params.allowlist_bed)
    ch_versions = ch_versions.mix(SURVIVOR_FILTER.out.versions)
    ch_filtered_all = SURVIVOR_FILTER.out.filtered_all
    ch_filtered_vcf = SURVIVOR_FILTER.out.filtered_vcf
    ch_filtered_tsv = SURVIVOR_FILTER.out.filtered_tsv
    ch_filtered_annote = SURVIVOR_FILTER.out.annote

    //
    // MODULE: Run Survivor Stats
    //
    SURVIVOR_STATS(ch_filtered_vcf, -1, -1, -1)
    ch_versions = ch_versions.mix(SURVIVOR_STATS.out.versions)
    ch_multiqc_files  = ch_multiqc_files.mix(SURVIVOR_STATS.out.stats.collect{it[1]}.ifEmpty([]))

    //
    // MODULE: Run CrosSV
    //

    ch_crossv_input = ch_bam_pairs
        .map { meta, bam_t, bai_t, bam_n, bai_n ->
            tuple(meta.patient, meta.id, meta, bam_t, bai_t, bam_n, bai_n)
        }
        .combine(ch_bed_files_checked, by: 0)
        .map { patient, sample_id, meta, bam_t, bai_t, bam_n, bai_n, bed_file ->
            tuple(sample_id, meta, bam_t, bai_t, bam_n, bai_n, bed_file)
        }
        .join(ch_delly_vcf )
        .join(ch_gridss_vcf)
        .join(ch_manta_vcf )
        .join(ch_recall_vcf)
        .join(ch_svaba_vcf )
        .join(ch_filtered_tsv.map { meta, tsv -> tuple(meta.id, meta, tsv) })
        .map { sample_id, meta_bam, bam_t, bai_t, bam_n, bai_n, bed_file,
               meta_delly, delly_vcf, meta_gridss, gridss_vcf, meta_manta, manta_vcf,
               meta_recall, recall_vcf, meta_svaba, svaba_vcf, meta_tsv, tsv ->
               tuple(meta_bam, bam_t, bai_t, bam_n, bai_n,
                     delly_vcf, gridss_vcf, manta_vcf, recall_vcf, svaba_vcf, tsv, bed_file)
        }

    CROSSV(ch_crossv_input)
    ch_versions = ch_versions.mix(CROSSV.out.versions)
    ch_crossv_tsv = CROSSV.out.tsv
    ch_crossv_annote = CROSSV.out.annote
    ch_crossv_bam_bai = CROSSV.out.bam.join(CROSSV.out.bai)

    //
    // MODULE: Run iAnnotateSV 
    //

    ch_prior_patients = ch_bed_files_checked
        .map { patient, bed_file -> patient }
        .toList()
        .map { patients -> [patients] }
    ch_annotate_survivor_tsv = ch_filtered_tsv
        .combine(ch_prior_patients)
        .filter { meta, tsv, prior_patients -> !prior_patients.contains(meta.patient) }
        .map { meta, tsv, prior_patients -> tuple(meta.id, meta, tsv) }
    ch_annotate_survivor_annote = ch_filtered_annote
        .combine(ch_prior_patients)
        .filter { meta, annote_input, prior_patients -> !prior_patients.contains(meta.patient) }
        .map { meta, annote_input, prior_patients -> tuple(meta.id, annote_input) }
    ch_annotate_input_survivor = ch_annotate_survivor_tsv
        .join(ch_annotate_survivor_annote, by: 0)
    ch_annotate_input_crossv = ch_crossv_tsv
        .map { meta, tsv -> tuple(meta.id, meta, tsv) }
        .join(ch_crossv_annote.map { meta, annote -> tuple(meta.id, annote) }, by: 0)
    ch_annotate_input = ch_annotate_input_survivor
        .mix(ch_annotate_input_crossv)
        .map { sample_id, meta, tsv, annote_input -> tuple(meta, tsv, annote_input) }

    IANNOTATESV(ch_annotate_input, params.genome)
    ch_versions = ch_versions.mix(IANNOTATESV.out.versions)
    ch_annotated_tsv = IANNOTATESV.out.tsv
    ch_annotated_tsv
        .collectFile( keepHeader: true, skip: 1, storeDir: "${params.outdir}" ) { meta, tsv -> 
            [ 'Pool_AllAnnotatedSVs.txt', tsv ]
        }
    ch_annotated_ann = IANNOTATESV.out.ann
    ch_annotated_tsv_with_svs = ch_annotated_tsv
        .filter { meta, tsv ->
            tsv.readLines().size() > 1
        }
        .map { meta, tsv -> tuple(meta.patient, meta, tsv) }


     //
    // MODULE: Run SeraCare Check-Up
    //
    ch_seracare_sample = ch_annotated_tsv
        .filter { meta, file -> 
            meta.id.contains("SeraCare") || meta.id.contains("SRCR")
        }
    SERACARE_CHECKUP(ch_seracare_sample)
    ch_versions = ch_versions.mix(SERACARE_CHECKUP.out.versions)

    //
    // MODULE: MultiQC
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'svtorm_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }
    ch_multiqc_config        = Channel.fromPath(
        "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        Channel.fromPath(params.multiqc_config, checkIfExists: true) :
        Channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        Channel.fromPath(params.multiqc_logo, checkIfExists: true) :
        Channel.empty()
    summary_params      = paramsSummaryMap(
        workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description                = Channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )
    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        []
    )

    emit:
    multiqc_report = MULTIQC.out.report.toList()
    versions       = ch_versions

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                                                                            THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
