process DESEQ2 {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-de:1.0.0"

    input:
    tuple val(meta), path(counts), path(txi), path(metadata), path(contrasts)

    output:
    tuple val(meta), path("${prefix}.deseq2")                                         , emit: bundle
    tuple val(meta), path("${prefix}.deseq2/tables/${prefix}.normalized_counts.tsv")  , emit: normalized_counts
    tuple val(meta), path("${prefix}.deseq2/tables/${prefix}.vst.tsv")                , emit: vst
    tuple val(meta), path("${prefix}.deseq2/tables/${prefix}.vst_batch_corrected.tsv"), emit: vst_batch_corrected, optional: true
    tuple val(meta), path("${prefix}.deseq2/tables/*.deseq2.results.tsv")             , emit: results, optional: true
    tuple val(meta), path("${prefix}.deseq2/tables/${prefix}.sample_metadata.tsv")    , emit: sample_metadata
    tuple val(meta), path("${prefix}.deseq2/tables/${prefix}.contrasts.resolved.tsv") , emit: contrasts
    tuple val(meta), path("${prefix}.deseq2/${prefix}.dds.rds")                       , emit: dds
    path "versions.yml"                                                               , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'deseq2.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.deseq2/tables
    for table in normalized_counts vst vst_batch_corrected sample_metadata contrasts.resolved de_summary size_factors stub.deseq2.results; do
        touch ${prefix}.deseq2/tables/${prefix}.\${table}.tsv
    done
    touch ${prefix}.deseq2/${prefix}.dds.rds

    cat <<-END_MANIFEST > ${prefix}.deseq2/manifest.json
    {
      "schema_version": "1.0",
      "module": "deseq2",
      "analysis_id": "${meta.id}",
      "status": "skipped",
      "status_reason": "stub",
      "params": {},
      "artifacts": [],
      "metrics": {},
      "warnings": []
    }
    END_MANIFEST

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')
        bioconductor-deseq2: \$(Rscript -e 'cat(as.character(packageVersion("DESeq2")))')
        bioconductor-limma: \$(Rscript -e 'cat(as.character(packageVersion("limma")))')
        bioconductor-apeglm: \$(Rscript -e 'cat(as.character(packageVersion("apeglm")))')
        r-ashr: \$(Rscript -e 'cat(as.character(packageVersion("ashr")))')
    END_VERSIONS
    """
}
