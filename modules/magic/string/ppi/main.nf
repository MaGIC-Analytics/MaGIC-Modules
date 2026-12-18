process STRING_PPI {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-enrich:1.0.2"

    input:
    tuple val(meta), path(results)
    path string_db
    path figure_code

    output:
    tuple val(meta), path("${prefix}.string_ppi"), emit: bundle
    path "versions.yml"                          , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'string_ppi.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.string_ppi

    cat <<-END_MANIFEST > ${prefix}.string_ppi/manifest.json
    {
      "schema_version": "1.0",
      "module": "string_ppi",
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
        r-igraph: \$(Rscript -e 'cat(as.character(packageVersion("igraph")))')
        r-ggraph: \$(Rscript -e 'cat(as.character(packageVersion("ggraph")))')
    END_VERSIONS
    """
}
