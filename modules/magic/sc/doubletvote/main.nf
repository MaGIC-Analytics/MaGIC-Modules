process SC_DOUBLETVOTE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    tuple val(meta), path(scdblfinder, stageAs: 'input/*'), path(scdblfinder_summary, stageAs: 'input/*'), path(doubletspy, stageAs: 'input/*'), path(doubletspy_summary, stageAs: 'input/*')

    output:
    tuple val(meta), path("${prefix}.doublets.tsv")        , emit: doublets
    tuple val(meta), path("${prefix}.doublet_summary.json"), emit: summary
    path "versions.yml"                                    , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'sc_doubletvote.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'barcode\\tscdblfinder_score\\tscdblfinder_call\\tdoubletdetection_score\\tdoubletdetection_call\\tsolo_or_scrublet_score\\tsolo_or_scrublet_call\\tthird_caller\\tdoublet_votes\\tdoublet_consensus\\n' > ${prefix}.doublets.tsv
    cat <<-END_SUMMARY > ${prefix}.doublet_summary.json
    {
      "capture_id": "${meta.id}",
      "skipped": true,
      "skip_reason": "stub",
      "third_caller": null,
      "cells": 0,
      "callers": {},
      "consensus": null,
      "expected_rate": null,
      "warnings": []
    }
    END_SUMMARY

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """
}
