nextflow.enable.dsl = 2

include { FETCH_REFERENCE } from '../../modules/fetch_reference'
include { VALIDATE_EVIDENCE } from '../../modules/validate_evidence'

/*
 * AREE RNA-seq reanalysis: FastQC -> Salmon (decoy-aware selective alignment) -> tximport/DESeq2
 * -> AREE processed evidence, exact-ID mappings and RefSeq annotations, ready for `aree harmonize`.
 * Supports paired-end, single-end (empty fastq_2), blocking covariates, technical-replicate
 * collapsing, and 3' tag-seq (QuantSeq via --tag_seq true).
 *
 * Reads are not trimmed: Salmon's selective alignment soft-clips adapters and low-quality ends,
 * matching the published AREE reanalyses of PRJNA694496 and PRJNA516762.
 */

def required(name) {
    if (!params[name]) {
        error "Missing required parameter --${name} (see workflows/rnaseq/README.md)"
    }
    return params[name]
}

def shQuote(value) {
    return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process FASTQC {
    tag "${sample}"
    label 'bio'
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(sample), val(single_end), path(reads)

    output:
    path "*_fastqc.{zip,html}"

    script:
    def fastq_args = reads instanceof Collection ? reads.join(' ') : "${reads}"
    """
    fastqc --threads ${task.cpus} --quiet ${fastq_args}
    """

    stub:
    def touch_args = single_end
        ? "${sample}_1_fastqc.zip ${sample}_1_fastqc.html"
        : "${sample}_1_fastqc.zip ${sample}_1_fastqc.html ${sample}_2_fastqc.zip ${sample}_2_fastqc.html"
    """
    touch ${touch_args}
    """
}

process SALMON_INDEX {
    label 'bio'
    publishDir "${params.outdir}/reference", mode: 'copy', enabled: params.publish_index

    input:
    path transcripts
    path decoys

    output:
    path "salmon_index"

    script:
    def decoy_arg = decoys.name == 'NO_DECOYS' ? '' : "--decoys ${decoys}"
    """
    salmon index --transcripts ${transcripts} ${decoy_arg} --keepDuplicates \\
        --index salmon_index --threads ${task.cpus}
    """

    stub:
    """
    mkdir salmon_index && touch salmon_index/versionInfo.json
    """
}

process SALMON_QUANT {
    tag "${sample}"
    label 'bio'
    publishDir "${params.outdir}/salmon", mode: 'copy'

    input:
    tuple val(sample), val(single_end), path(reads)
    path index

    output:
    path "${sample}"

    script:
    def fastq_list = reads instanceof Collection ? reads : [reads]
    def read_args = single_end
        ? "--unmatedReads ${fastq_list[0]}"
        : "--mates1 ${fastq_list[0]} --mates2 ${fastq_list[1]}"
    // Salmon 1.10 forbids bias correction alongside --noLengthCorrection; single-end also omits --gcBias.
    def bias_and_length_args = params.tag_seq
        ? '--noLengthCorrection'
        : (single_end ? '--seqBias' : '--seqBias --gcBias')
    """
    salmon quant --index ${index} --libType A ${read_args} ${bias_and_length_args} \\
        --threads ${task.cpus} --validateMappings --output ${sample}
    """

    stub:
    """
    mkdir -p ${sample}/aux_info
    touch ${sample}/quant.sf
    echo '{"num_processed": 1, "num_mapped": 1, "percent_mapped": 100.0}' > ${sample}/aux_info/meta_info.json
    """
}

process SALMON_QC {
    label 'aree'
    publishDir "${params.outdir}/salmon", mode: 'copy'

    input:
    path quant_dirs, stageAs: 'quant/*'
    path design

    output:
    path "salmon_qc_summary.tsv"

    script:
    """
    python ${params.scripts_dir}/summarize_salmon_qc.py --quant-dir quant --design-sheet ${design} \\
        --output salmon_qc_summary.tsv
    """

    stub:
    """
    touch salmon_qc_summary.tsv
    """
}

process DESEQ2 {
    label 'bio'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path quant_dirs, stageAs: 'quant/*'
    path design
    path tx2gene

    output:
    path "deseq2/${params.test_level}_vs_${params.reference_level}_deseq2_all_genes.tsv", emit: results
    path "deseq2/analysis_method.txt", emit: analysis_method
    path "deseq2/*", emit: all

    script:
    def extra_args = []
    if (params.ma_title)    extra_args << "--ma-title=${shQuote(params.ma_title)}"
    if (params.covariate)   extra_args << "--covariate=${shQuote(params.covariate)}"
    if (params.collapse_by) extra_args << "--collapse-by=${shQuote(params.collapse_by)}"
    if (params.tag_seq)     extra_args << "--tag-seq=yes"
    def extra = extra_args.join(' ')
    def method_template = params.tag_seq
        ? 'Salmon_${salmon_versions}_noLengthCorrection_${r_versions}_tagseq_counts_unshrunk_effect'
        : 'Salmon_${salmon_versions}_${r_versions}_unshrunk_effect'
    """
    Rscript ${params.scripts_dir}/run_salmon_tximport_deseq2.R quant ${design} ${tx2gene} deseq2 \\
        --reference=${shQuote(params.reference_level)} --test=${shQuote(params.test_level)} \\
        --replicates=${params.replicates} --min-samples=${params.min_samples} ${extra}

    # Record the versions that actually ran, for the evidence rows' analysis_method.
    salmon_versions=\$(sed -n 's/.*"salmon_version": *"\\([^"]*\\)".*/\\1/p' quant/*/aux_info/meta_info.json | sort -u)
    if [ "\$(echo "\$salmon_versions" | wc -l)" -ne 1 ] || [ -z "\$salmon_versions" ]; then
        echo "expected one Salmon version across samples, found: \$salmon_versions" >&2
        exit 1
    fi
    r_versions=\$(Rscript -e 'cat(sprintf("tximport_%s_DESeq2_%s", packageVersion("tximport"), packageVersion("DESeq2")))')
    echo "${method_template}" > deseq2/analysis_method.txt
    """

    stub:
    """
    mkdir deseq2 && touch deseq2/${params.test_level}_vs_${params.reference_level}_deseq2_all_genes.tsv
    echo "stub_analysis_method" > deseq2/analysis_method.txt
    """
}

process EXPORT_EVIDENCE {
    label 'aree'
    publishDir "${params.outdir}/evidence", mode: 'copy'

    input:
    path results
    path analysis_method
    path gff
    val reference_release

    output:
    path "${params.study_id}_rnaseq.tsv", emit: processed
    path "${params.study_id}_mapping.tsv", emit: mapping
    path "${params.study_id}_annotations.tsv", emit: annotations

    script:
    def flags = params.quality_flags.tokenize(',').collect { "--quality-flag ${shQuote(it.trim())}" }.join(' ')
    def comparison = params.sample_comparison ?: "${params.test_level}_vs_${params.reference_level}"
    """
    aree export-deseq2-evidence --results ${results} --gff ${gff} \\
        --processed ${params.study_id}_rnaseq.tsv --mapping ${params.study_id}_mapping.tsv \\
        --annotations ${params.study_id}_annotations.tsv --sample-comparison ${shQuote(comparison)} \\
        --reference-release ${shQuote(reference_release)} --analysis-method "\$(cat ${analysis_method})" ${flags}
    """

    stub:
    """
    touch ${params.study_id}_rnaseq.tsv ${params.study_id}_mapping.tsv ${params.study_id}_annotations.tsv
    """
}

workflow {
    required('study_id')
    required('test_level')
    def needs_ref_fetch = params.reference_accession && (!params.tx2gene || !params.gff || (!params.salmon_index && !params.transcripts))
    if (!params.reference_accession) {
        if (!params.salmon_index && !params.transcripts) {
            error "Provide --salmon_index (prebuilt), --transcripts, or --reference_accession"
        }
        required('tx2gene')
        required('gff')
    }

    reads = Channel
        .fromPath(required('samplesheet'), checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!row.sample || !row.fastq_1) {
                error "Sample sheet rows need sample and fastq_1: ${row}"
            }
            def fastq1 = file(row.fastq_1, checkIfExists: true)
            def fastq2Path = row.fastq_2 != null ? row.fastq_2.toString().trim() : ''
            if (fastq2Path) {
                tuple(row.sample, false, [fastq1, file(fastq2Path, checkIfExists: true)])
            } else {
                tuple(row.sample, true, [fastq1])
            }
        }
    design = file(required('design'), checkIfExists: true)

    // The release label must describe the reference actually used. The catalog can only vouch
    // for it when both the tx2gene map and the GFF come from the catalog entry.
    def release_from_catalog = needs_ref_fetch && !params.tx2gene && !params.gff
    if (!params.reference_release && !release_from_catalog) {
        error "Missing required parameter --reference_release: name the assembly and annotation release " +
            "of the reference you supplied (e.g. GCF_963853765.1-RS_2024_06). It is only filled in " +
            "automatically when --reference_accession provides both the tx2gene map and the GFF."
    }

    if (needs_ref_fetch) {
        def catalog = params.reference_catalog ? file(params.reference_catalog, checkIfExists: true) : file('NO_CATALOG')
        fetched = FETCH_REFERENCE(params.reference_accession, catalog)
        tx2gene = params.tx2gene ? Channel.value(file(params.tx2gene, checkIfExists: true)) : fetched.tx2gene
        gff = params.gff ? Channel.value(file(params.gff, checkIfExists: true)) : fetched.gff
        transcripts_ch = params.transcripts ? Channel.value(file(params.transcripts, checkIfExists: true)) : fetched.transcripts
        decoys_ch = params.decoys
            ? Channel.value(file(params.decoys, checkIfExists: true))
            : (params.include_genome_decoys && !params.transcripts ? fetched.decoys : Channel.value(file("${projectDir}/assets/NO_DECOYS")))
    } else {
        tx2gene = file(required('tx2gene'), checkIfExists: true)
        gff = file(required('gff'), checkIfExists: true)
        transcripts_ch = params.transcripts ? file(params.transcripts, checkIfExists: true) : Channel.empty()
        decoys_ch = params.decoys ? file(params.decoys, checkIfExists: true) : file("${projectDir}/assets/NO_DECOYS")
    }

    if (!params.skip_fastqc) {
        FASTQC(reads)
    }
    index = params.salmon_index
        ? Channel.value(file(params.salmon_index, checkIfExists: true))
        : SALMON_INDEX(transcripts_ch, decoys_ch)
    quant = SALMON_QUANT(reads, index).collect()
    SALMON_QC(quant, design)
    DESEQ2(quant, design, tx2gene)
    reference_release = params.reference_release
        ? Channel.value(params.reference_release)
        : fetched.manifest.map { new groovy.json.JsonSlurper().parse(it.toFile()).annotation_release }
    EXPORT_EVIDENCE(DESEQ2.out.results, DESEQ2.out.analysis_method, gff, reference_release)
    if (params.validate_evidence) {
        VALIDATE_EVIDENCE(
            EXPORT_EVIDENCE.out.processed,
            EXPORT_EVIDENCE.out.mapping,
            EXPORT_EVIDENCE.out.annotations,
        )
    }
}
