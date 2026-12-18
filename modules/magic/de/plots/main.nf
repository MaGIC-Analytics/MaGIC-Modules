process DE_PLOTS {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-de:1.0.2"

    input:
    tuple val(meta), path(vst), path(vst_batch_corrected), path(normalized_counts), path(sample_metadata), path(contrasts), path(results), path(counts)
    path genes_of_interest
    path figure_code

    output:
    tuple val(meta), path("${prefix}.de_plots"), emit: bundle
    path "versions.yml"                        , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'de_plots.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.de_plots

    cat <<-END_MANIFEST > ${prefix}.de_plots/manifest.json
    {
      "schema_version": "1.0",
      "module": "de_plots",
      "analysis_id": "${meta.id}",
      "status": "skipped",
      "status_reason": "stub",
      "params": {},
      "artifacts": [],
      "metrics": {},
      "warnings": []
    }
    END_MANIFEST

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')
        r-ggplot2: \$(Rscript -e 'cat(as.character(packageVersion("ggplot2")))')
        r-ggrepel: \$(Rscript -e 'cat(as.character(packageVersion("ggrepel")))')
        bioconductor-complexheatmap: \$(Rscript -e 'cat(as.character(packageVersion("ComplexHeatmap")))')
        r-circlize: \$(Rscript -e 'cat(as.character(packageVersion("circlize")))')
        r-ggvenndiagram: \$(Rscript -e 'cat(as.character(packageVersion("ggVennDiagram")))')
        r-upsetr: \$(Rscript -e 'cat(as.character(packageVersion("UpSetR")))')
        r-ragg: \$(Rscript -e 'cat(as.character(packageVersion("ragg")))')
        r-rcolorbrewer: \$(Rscript -e 'cat(as.character(packageVersion("RColorBrewer")))')
    END_VERSIONS
    """
}
