process SC_QC {
    tag "${meta.id}"
    label 'process_medium'
    label 'process_gpu'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    tuple val(meta), path(sample)

    output:
    tuple val(meta), path("${prefix}.qc.tsv.gz")       , emit: cells
    tuple val(meta), path("${prefix}.qc_summary.json") , emit: summary
    tuple val(meta), path("${prefix}.embedding.tsv.gz"), emit: embedding
    tuple val(meta), path("${prefix}.markers.tsv")     , emit: markers
    path "versions.yml"                                , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'sc_qc.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.qc.tsv.gz
    echo "" | gzip > ${prefix}.embedding.tsv.gz
    printf 'cluster\\trank\\tgene_id\\tgene_symbol\\n' > ${prefix}.markers.tsv
    cat <<-END_SUMMARY > ${prefix}.qc_summary.json
    {
      "sample": "${meta.id}",
      "status": "dropped",
      "status_reason": "stub",
      "cells": {},
      "warnings": []
    }
    END_SUMMARY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        scanpy: \$(python3 -c 'import importlib.metadata as m; print(m.version("scanpy"))')
        rapids-singlecell: \$(python3 -c 'import importlib.metadata as m; print(m.version("rapids-singlecell-cu12"))')
        anndata: \$(python3 -c 'import importlib.metadata as m; print(m.version("anndata"))')
        numpy: \$(python3 -c 'import importlib.metadata as m; print(m.version("numpy"))')
        pandas: \$(python3 -c 'import importlib.metadata as m; print(m.version("pandas"))')
    END_VERSIONS
    """
}
