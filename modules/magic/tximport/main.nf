process TXIMPORT {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-de:1.0.0"

    input:
    tuple val(meta), path("quants/*")
    tuple val(meta2), path(tx2gene)

    output:
    tuple val(meta), path("${prefix}.counts.tsv") , emit: counts
    tuple val(meta), path("${prefix}.tpm.tsv")    , emit: tpm
    tuple val(meta), path("${prefix}.lengths.tsv"), emit: lengths
    tuple val(meta), path("${prefix}.txi.rds")    , emit: txi
    path "versions.yml"                           , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    template 'tximport.R'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.counts.tsv
    touch ${prefix}.tpm.tsv
    touch ${prefix}.lengths.tsv
    touch ${prefix}.txi.rds

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')
        bioconductor-tximport: \$(Rscript -e 'cat(as.character(packageVersion("tximport")))')
    END_VERSIONS
    """
}
