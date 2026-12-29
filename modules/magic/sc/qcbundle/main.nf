process SC_QCBUNDLE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    tuple val(meta), path(cells, stageAs: 'input/cells/*'), path(qc_summaries, stageAs: 'input/qc_summaries/*'), path(embeddings, stageAs: 'input/embeddings/*'), path(markers, stageAs: 'input/markers/*'), path(doublet_summaries, stageAs: 'input/doublet_summaries/*'), path(ambient_summaries, stageAs: 'input/ambient_summaries/*'), path(capture_metrics, stageAs: 'input/capture_metrics/*')
    path figure_code
    path conventions

    output:
    tuple val(meta), path("${prefix}.qc_doublets")        , emit: bundle
    tuple val(meta), path("${prefix}.qc_samples.tsv")     , emit: samples
    tuple val(meta), path("${prefix}.dropped_samples.tsv"), emit: dropped
    path "versions.yml"                                   , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'sc_qcbundle.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.qc_doublets
    cat <<-END_MANIFEST > ${prefix}.qc_doublets/manifest.json
    {
      "schema_version": "1.2",
      "module": "qc_doublets",
      "analysis_id": "${meta.id}",
      "status": "skipped",
      "status_reason": "stub",
      "params": {},
      "artifacts": [],
      "metrics": {},
      "warnings": []
    }
    END_MANIFEST
    printf 'sample\\tstatus\\n' > ${prefix}.qc_samples.tsv
    printf 'sample\\tstage\\treason\\n' > ${prefix}.dropped_samples.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        matplotlib: \$(python3 -c 'import importlib.metadata as m; print(m.version("matplotlib"))')
        anndata: \$(python3 -c 'import importlib.metadata as m; print(m.version("anndata"))')
        numpy: \$(python3 -c 'import importlib.metadata as m; print(m.version("numpy"))')
        pandas: \$(python3 -c 'import importlib.metadata as m; print(m.version("pandas"))')
    END_VERSIONS
    """
}
