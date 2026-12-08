// Scaffold self-test process (task 02). Not a module: it proves, locally and in CI, that the
// shared test configuration, the test-data parameters, the Docker profile and the MagicManifest
// helper work end to end. It follows the magic module rules (PLAN.md 4.2, 4.3, 14.1 item 2).

process SCAFFOLD_SELFTEST {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/1340bf9bd68b2760272dfa0f7d62b3d6703505fd6899fd98407f2225e3917213/data'
        : 'community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41'}"

    input:
    tuple val(meta), path(bundle)
    path matrix

    output:
    tuple val(meta), path("copy/*")                     , emit: bundle
    tuple val(meta), path("${prefix}.matrix_summary.tsv"), emit: summary
    path "versions.yml"                                  , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir copy
    cp -RL ${bundle} copy/

    printf 'file\\tlines\\tcolumns\\n' > ${prefix}.matrix_summary.tsv
    printf '%s\\t%s\\t%s\\n' \\
        "${matrix}" \\
        "\$(wc -l < ${matrix} | tr -d ' ')" \\
        "\$(head -n 1 ${matrix} | awk -F'\\t' '{ print NF }')" \\
        >> ${prefix}.matrix_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p copy/${bundle}
    touch copy/${bundle}/manifest.json
    touch ${prefix}.matrix_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
