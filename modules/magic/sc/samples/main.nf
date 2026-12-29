process SC_SAMPLES {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    tuple val(meta), val(samples), path(filtered, stageAs: 'input/filtered/*'), path(unfiltered, stageAs: 'input/unfiltered/*'), path(denoised, stageAs: 'input/denoised/*'), path(ambient_summary, stageAs: 'input/ambient_summary/*'), path(doublets, stageAs: 'input/doublets/*'), path(doublet_summary, stageAs: 'input/doublet_summary/*'), path(assignments, stageAs: 'input/assignments/*'), path(splice, stageAs: 'input/splice/*')

    output:
    tuple val(meta), path("*.sample.h5ad"), emit: sample
    path "versions.yml"                   , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    template 'sc_samples.py'

    stub:
    objects = samples.collect { row -> "${row.sample}.sample.h5ad" }.unique().join(' ')
    """
    touch ${objects}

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
