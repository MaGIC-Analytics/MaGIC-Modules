// The denoised counts of a capture and their ambient summary, made for the tests by make_carrier.py
// from the filtered object. The meta key `carrier` holds the arguments of the script.

process MAKE_CARRIER {
    tag "${meta.id}"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    tuple val(meta), path(filtered)
    path script

    output:
    tuple val(meta), path("made/*.denoised.h5*")         , emit: denoised
    tuple val(meta), path("made/*.ambient_summary.json") , emit: summary

    script:
    """
    export NUMBA_CACHE_DIR="\$PWD/.numba" MPLCONFIGDIR="\$PWD/.mpl" CUPY_CACHE_DIR="\$PWD/.cupy"
    mkdir made
    python3 -I ${script} ${filtered} made ${meta.id} ${meta.carrier ?: ''}
    """
}
