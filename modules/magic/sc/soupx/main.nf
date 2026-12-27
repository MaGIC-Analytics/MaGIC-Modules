process SC_SOUPX {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-sc:1.0.0"

    input:
    tuple val(meta), path(filtered), path(unfiltered)

    output:
    tuple val(meta), path("${prefix}.denoised.h5ad")       , emit: denoised, optional: true
    tuple val(meta), path("${prefix}.ambient_summary.json"), emit: summary
    path "versions.yml"                                    , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'sc_soupx.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.denoised.h5ad
    cat <<-END_SUMMARY > ${prefix}.ambient_summary.json
    {
      "capture_id": "${meta.id}",
      "method": "soupx",
      "skipped": true,
      "skip_reason": "stub",
      "cells": 0,
      "is_integer": null,
      "warnings": []
    }
    END_SUMMARY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')
        r-soupx: \$(Rscript -e 'cat(as.character(packageVersion("SoupX")))')
        bioconductor-anndatar: \$(Rscript -e 'cat(as.character(packageVersion("anndataR")))')
    END_VERSIONS
    """
}
