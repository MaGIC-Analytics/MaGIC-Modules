process QUARTO_REPORT {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-report:1.0.0"

    input:
    tuple val(meta), path(bundles, stageAs: 'bundles/*')
    path qmd

    output:
    tuple val(meta), path("${prefix}.html"), emit: html
    path "versions.yml"                    , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    args = task.ext.args ?: ''
    """
    # The task directory is a Quarto project (_quarto.yml below), and quarto render walks it for
    # input files at start-up, skipping only hidden paths. Every folder that changes during the
    # render must therefore be hidden: a visible tmp/ raced with that walk on a cluster file system.
    export HOME="\$PWD"
    export TMPDIR="\$PWD/.tmp"
    export XDG_CACHE_HOME="\$PWD/.cache"
    export XDG_DATA_HOME="\$PWD/.local/share"
    export XDG_RUNTIME_DIR="\$PWD/.run"
    mkdir -p "\$TMPDIR" "\$XDG_CACHE_HOME" "\$XDG_DATA_HOME" "\$XDG_RUNTIME_DIR"

    # Options from ext.args: --title and --subtitle only, each limited to a safe character set
    # (the values go into params.yml and the HTML title).
    magic_report_title='MAGIC RNA-seq differential expression report'
    magic_report_subtitle=''
    magic_report_re='^[A-Za-z0-9 _.,:()/+-]{0,120}\$'
    magic_report_options() {
        while [ "\$#" -gt 0 ]; do
            case "\$1" in
                --title|--subtitle)
                    if [ "\$#" -lt 2 ]; then
                        echo "QUARTO_REPORT input error: option \$1 needs a value" >&2
                        exit 1
                    fi
                    if ! ( export LC_ALL=C; [[ "\$2" =~ \$magic_report_re ]] ); then
                        echo "QUARTO_REPORT input error: option \$1 may contain only letters, digits, spaces and _ . , : ( ) / + - (at most 120 characters)" >&2
                        exit 1
                    fi
                    if [ "\$1" = "--title" ]; then magic_report_title="\$2"; else magic_report_subtitle="\$2"; fi
                    shift 2
                    ;;
                *)
                    echo "QUARTO_REPORT input error: unknown option '\$1' (allowed: --title, --subtitle)" >&2
                    exit 1
                    ;;
            esac
        done
    }
    magic_report_options ${args}

    # The rendered copy of the template (Quarto writes beside its source; never render a symlink
    # in place). Copy to a temporary name first so a template staged as report.qmd also works.
    cp -L "${qmd}" .magic_report_template.qmd
    if [ -L report.qmd ]; then rm report.qmd; fi
    mv .magic_report_template.qmd report.qmd

    # Without a project file here Quarto searches parent directories for one.
    [ -e _quarto.yml ] || printf 'project:\\n  type: default\\n' > _quarto.yml
    mkdir -p bundles
    printf 'title: "%s"\\nsubtitle: "%s"\\nbundles_dir: "bundles"\\n' "\$magic_report_title" "\$magic_report_subtitle" > params.yml

    quarto render report.qmd \\
        --execute-params params.yml \\
        -M embed-resources:true \\
        --output ${prefix}.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')
        r-knitr: \$(Rscript -e 'cat(as.character(packageVersion("knitr")))')
        r-rmarkdown: \$(Rscript -e 'cat(as.character(packageVersion("rmarkdown")))')
        r-dt: \$(Rscript -e 'cat(as.character(packageVersion("DT")))')
        r-htmltools: \$(Rscript -e 'cat(as.character(packageVersion("htmltools")))')
        r-jsonlite: \$(Rscript -e 'cat(as.character(packageVersion("jsonlite")))')
        r-base64enc: \$(Rscript -e 'cat(as.character(packageVersion("base64enc")))')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    args = task.ext.args ?: ''
    """
    touch ${prefix}.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')
        r-knitr: \$(Rscript -e 'cat(as.character(packageVersion("knitr")))')
        r-rmarkdown: \$(Rscript -e 'cat(as.character(packageVersion("rmarkdown")))')
        r-dt: \$(Rscript -e 'cat(as.character(packageVersion("DT")))')
        r-htmltools: \$(Rscript -e 'cat(as.character(packageVersion("htmltools")))')
        r-jsonlite: \$(Rscript -e 'cat(as.character(packageVersion("jsonlite")))')
        r-base64enc: \$(Rscript -e 'cat(as.character(packageVersion("base64enc")))')
    END_VERSIONS
    """
}
