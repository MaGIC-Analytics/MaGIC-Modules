// Tables and summaries in the form of SC_QC and SC_INGEST for synthetic samples, made for the tests by
// make_tables.py. The meta key `make` holds the arguments of the script.

process MAKE_TABLES {
    tag "${meta.id}"
    container "ghcr.io/magic-analytics/magic-py-sc-core:1.0.0"

    input:
    val meta
    path script

    output:
    tuple val(meta), path("*.qc.tsv.gz"), path("*.qc_summary.json"), path("*.embedding.tsv.gz"), path("*.metrics.json"), emit: tables

    script:
    """
    python3 -I ${script} ${meta.make}
    """
}
