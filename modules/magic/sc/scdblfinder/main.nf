process SC_SCDBLFINDER {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-sc:1.0.0"

    input:
    tuple val(meta), path(filtered), path(known_doublets)

    output:
    tuple val(meta), path("${prefix}.scdblfinder.tsv")         , emit: calls
    tuple val(meta), path("${prefix}.scdblfinder_summary.json"), emit: summary
    path "versions.yml"                                        , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'sc_scdblfinder.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'barcode\\tscdblfinder_score\\tscdblfinder_call\\n' > ${prefix}.scdblfinder.tsv
    cat <<-END_SUMMARY > ${prefix}.scdblfinder_summary.json
    {
      "capture_id": "${meta.id}",
      "skipped": true,
      "skip_reason": "stub",
      "cells": 0,
      "callers": {},
      "warnings": []
    }
    END_SUMMARY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')
        bioconductor-scdblfinder: \$(Rscript -e 'cat(as.character(packageVersion("scDblFinder")))')
        r-xgboost: \$(Rscript -e 'cat(as.character(packageVersion("xgboost")))')
        bioconductor-anndatar: \$(Rscript -e 'cat(as.character(packageVersion("anndataR")))')
    END_VERSIONS
    """
}
