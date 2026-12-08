process PATHWAY {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-enrich:1.0.0"

    input:
    tuple val(meta), path(results)
    path geneset_db
    path extra_gmt

    output:
    tuple val(meta), path("${prefix}.pathway"), emit: bundle
    path "versions.yml"                       , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'pathway.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.pathway/tables ${prefix}.pathway/plots

    cat <<-END_MANIFEST > ${prefix}.pathway/manifest.json
    {
      "schema_version": "1.0",
      "module": "pathway",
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
        bioconductor-fgsea: \$(Rscript -e 'cat(as.character(packageVersion("fgsea")))')
        bioconductor-clusterprofiler: \$(Rscript -e 'cat(as.character(packageVersion("clusterProfiler")))')
        bioconductor-biocparallel: \$(Rscript -e 'cat(as.character(packageVersion("BiocParallel")))')
        r-ggplot2: \$(Rscript -e 'cat(as.character(packageVersion("ggplot2")))')
        r-cowplot: \$(Rscript -e 'cat(as.character(packageVersion("cowplot")))')
        r-ragg: \$(Rscript -e 'cat(as.character(packageVersion("ragg")))')
        r-jsonlite: \$(Rscript -e 'cat(as.character(packageVersion("jsonlite")))')
    END_VERSIONS
    """
}
