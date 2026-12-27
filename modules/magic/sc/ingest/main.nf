process SC_INGEST {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    tuple val(meta), path(matrix, stageAs: 'input/matrix/*'), path(raw_matrix, stageAs: 'input/raw/*'), path(velocity_matrix, stageAs: 'input/velocity/*'), path(source_metrics, stageAs: 'input/metrics/*')
    path genes, stageAs: 'input/genes/*'
    path exogenous_features, stageAs: 'input/exogenous/*'
    path name_rules, stageAs: 'input/rules/*'

    output:
    tuple val(meta), path("${prefix}.filtered.h5ad")     , emit: filtered
    tuple val(meta), path("${prefix}.unfiltered.h5ad")   , emit: unfiltered, optional: true
    tuple val(meta), path("${prefix}.metrics.json")      , emit: metrics
    tuple val(meta), path("${prefix}.ingest_summary.tsv"), emit: summary
    path "versions.yml"                                  , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'sc_ingest.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.filtered.h5ad ${prefix}.unfiltered.h5ad
    printf 'object\\tkey\\tvalue\\n' > ${prefix}.ingest_summary.tsv
    cat <<-END_METRICS > ${prefix}.metrics.json
    {
      "capture_id": "${meta.id}",
      "source": null,
      "alignment": {},
      "cell_calling": {},
      "warnings": []
    }
    END_METRICS

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
        anndata: \$(python3 -c 'import importlib.metadata as m; print(m.version("anndata"))')
        h5py: \$(python3 -c 'import importlib.metadata as m; print(m.version("h5py"))')
        numpy: \$(python3 -c 'import importlib.metadata as m; print(m.version("numpy"))')
        pandas: \$(python3 -c 'import importlib.metadata as m; print(m.version("pandas"))')
        scipy: \$(python3 -c 'import importlib.metadata as m; print(m.version("scipy"))')
    END_VERSIONS
    """
}
