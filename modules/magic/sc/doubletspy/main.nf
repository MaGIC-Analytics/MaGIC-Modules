process SC_DOUBLETSPY {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    tuple val(meta), path(filtered)

    output:
    tuple val(meta), path("${prefix}.doubletspy.tsv")         , emit: calls
    tuple val(meta), path("${prefix}.doubletspy_summary.json"), emit: summary
    path "versions.yml"                                       , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'sc_doubletspy.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'barcode\\tdoubletdetection_score\\tdoubletdetection_call\\tsolo_or_scrublet_score\\tsolo_or_scrublet_call\\tthird_caller\\n' > ${prefix}.doubletspy.tsv
    cat <<-END_SUMMARY > ${prefix}.doubletspy_summary.json
    {
      "capture_id": "${meta.id}",
      "skipped": true,
      "skip_reason": "stub",
      "third_caller": null,
      "cells": 0,
      "callers": {},
      "warnings": []
    }
    END_SUMMARY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        doubletdetection: \$(python3 -c 'import importlib.metadata as m; print(m.version("doubletdetection"))')
        phenograph: \$(python3 -c 'import importlib.metadata as m; print(m.version("PhenoGraph"))')
        scvi-tools: \$(python3 -c 'import importlib.metadata as m; print(m.version("scvi-tools"))')
        scrublet: \$(python3 -c 'import importlib.metadata as m; print(m.version("scrublet"))')
        pytorch: \$(python3 -c 'import importlib.metadata as m; print(m.version("torch"))')
        anndata: \$(python3 -c 'import importlib.metadata as m; print(m.version("anndata"))')
    END_VERSIONS
    """
}
