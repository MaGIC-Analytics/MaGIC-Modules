// A sample object changed for the tests by edit_sample.py, or a synthetic one (no object given). The
// meta key `edit` holds the arguments of the script.

process EDIT_SAMPLE {
    tag "${meta.id}"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    tuple val(meta), path(sample, stageAs: 'given/*')
    path script

    output:
    tuple val(meta), path("*.sample.h5ad"), emit: sample

    script:
    """
    export NUMBA_CACHE_DIR="\$PWD/.numba" MPLCONFIGDIR="\$PWD/.mpl" CUPY_CACHE_DIR="\$PWD/.cupy"
    python3 -I ${script} ${meta.id} ${sample} ${meta.edit}
    """
}
