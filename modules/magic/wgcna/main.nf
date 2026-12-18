process WGCNA {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-enrich:1.0.2"

    input:
    tuple val(meta), path(vst), path(sample_metadata)
    path figure_code

    output:
    tuple val(meta), path("${prefix}.wgcna"), emit: bundle
    path "versions.yml"                     , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'wgcna.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.wgcna

    cat <<-END_MANIFEST > ${prefix}.wgcna/manifest.json
    {
      "schema_version": "1.0",
      "module": "wgcna",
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
        r-wgcna: \$(Rscript -e 'cat(as.character(packageVersion("WGCNA")))')
    END_VERSIONS
    """
}
