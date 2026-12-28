process SC_CELLBENDER {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-py-cellbender:1.0.0"

    input:
    tuple val(meta), path(filtered), path(unfiltered)

    output:
    tuple val(meta), path("${prefix}.denoised.h5ad")         , emit: denoised, optional: true
    tuple val(meta), path("${prefix}.ambient_summary.json")  , emit: summary
    tuple val(meta), path("${prefix}.cellbender_report.html"), emit: report, optional: true
    tuple val(meta), path("${prefix}.cellbender.log")        , emit: log, optional: true
    path "versions.yml"                                      , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'sc_cellbender.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.denoised.h5ad ${prefix}.cellbender_report.html ${prefix}.cellbender.log
    cat <<-END_SUMMARY > ${prefix}.ambient_summary.json
    {
      "capture_id": "${meta.id}",
      "method": "cellbender",
      "skipped": true,
      "skip_reason": "stub",
      "cells": 0,
      "is_integer": null,
      "warnings": []
    }
    END_SUMMARY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        cellbender: \$(python3 -c 'import importlib.metadata as m; print(m.version("cellbender"))')
        pytorch: \$(python3 -c 'import importlib.metadata as m; print(m.version("torch"))')
        anndata: \$(python3 -c 'import importlib.metadata as m; print(m.version("anndata"))')
    END_VERSIONS
    """
}
