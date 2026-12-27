process CELLRANGER_BUILDREF {
    tag "${meta.id}"
    label 'process_high'

    // Local vendor image: built from the release archive on the machine that runs it and
    // never pulled from a registry.
    container "ghcr.io/magic-analytics/cellranger:11.0.0-1"

    input:
    tuple val(meta), path(fasta), path(gtf)

    output:
    tuple val(meta), path("${prefix}", type: 'dir'), emit: reference
    path "versions.yml"                            , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("CELLRANGER_BUILDREF runs only in the Cell Ranger container image; conda and mamba are not supported.")
    }
    // --disable-ui is fixed: Cell Ranger serves a web interface on a TCP port by default, and a
    // task must never open a port on a compute node. One given in ext.args is dropped, so the
    // flag reaches Cell Ranger once.
    def args = (task.ext.args ?: '').replaceAll(/(^|\s)--disable-ui(?=\s|\z)/, ' ').trim()
    prefix = task.ext.prefix ?: "${meta.id}"
    // buildref reads a plain FASTA only (a gzipped one is refused); a gzipped GTF is accepted
    def fasta_name = fasta.name.endsWith('.gz') ? fasta.name.substring(0, fasta.name.length() - 3) : fasta.name
    def unpack = fasta.name.endsWith('.gz') ? "gzip -cd ${fasta} > ${fasta_name}" : ''
    def memory = task.memory ? "--memgb ${task.memory.toGiga()} --localmem ${task.memory.toGiga()}" : ''
    """
    set -euo pipefail
    export TENX_DISABLE_TELEMETRY=1

    # A Flex probe set is checked against the reference version, so the version is always set.
    case " ${args} " in
        *" --ref-version "* | *" --ref-version="*) ;;
        *)
            echo "Reference ${meta.id}: --ref-version is required in ext.args; Flex probe sets are checked against the reference version." >&2
            exit 64
            ;;
    esac
    case " ${args} " in
        *" --uiport "* | *" --uiport="*)
            echo "Reference ${meta.id}: --uiport is refused; the module always runs Cell Ranger with --disable-ui." >&2
            exit 64
            ;;
    esac

    ${unpack}

    status=0
    cellranger buildref gex \\
        --genome ${prefix} \\
        --fasta ${fasta_name} \\
        --genes ${gtf} \\
        --nthreads ${task.cpus} \\
        --localcores ${task.cpus} \\
        ${memory} \\
        --disable-ui \\
        ${args} > buildref.log 2>&1 || status=\$?
    cat buildref.log
    if [ "\$status" -ne 0 ]; then
        echo "Reference ${meta.id}: cellranger buildref gex failed with exit status \$status; the end of its output:" >&2
        tail -n 20 buildref.log >&2
        exit "\$status"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: \$(cellranger --version | sed 's/^cellranger //')
    END_VERSIONS
    """

    stub:
    def args = (task.ext.args ?: '').replaceAll(/(^|\s)--disable-ui(?=\s|\z)/, ' ').trim()
    prefix = task.ext.prefix ?: "${meta.id}"
    // the stub runs in any image, so the version is the one of the module's container
    def version = '11.0.0'
    """
    case " ${args} " in
        *" --ref-version "* | *" --ref-version="*) ;;
        *)
            echo "Reference ${meta.id}: --ref-version is required in ext.args; Flex probe sets are checked against the reference version." >&2
            exit 64
            ;;
    esac
    case " ${args} " in
        *" --uiport "* | *" --uiport="*)
            echo "Reference ${meta.id}: --uiport is refused; the module always runs Cell Ranger with --disable-ui." >&2
            exit 64
            ;;
    esac

    mkdir -p ${prefix}/fasta ${prefix}/genes ${prefix}/star
    touch ${prefix}/fasta/genome.fa ${prefix}/fasta/genome.fa.fai
    echo "" | gzip > ${prefix}/genes/genes.gtf.gz
    touch ${prefix}/star/Genome ${prefix}/star/SA ${prefix}/star/SAindex
    echo '{"genomes": ["${prefix}"]}' > ${prefix}/reference.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: ${version}
    END_VERSIONS
    """
}
