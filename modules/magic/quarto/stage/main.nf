process QUARTO_STAGE {
    tag "${meta.id}:${qmd.baseName}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-r-sc-base:1.0.0"

    input:
    tuple val(meta), path(qmd)
    path(bundles, stageAs: 'secondary/*')
    path(primary, stageAs: 'primary/*')

    output:
    tuple val(meta), path("secondary/notebooks/${stage}.qmd"), path("secondary/notebooks/${stage}.params.yml"), path("secondary/notebooks/_freeze/${stage}"), emit: stage
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // The stage name is the notebook's base name. A name outside the allowed form is never
    // written into the script; the script then stops with a message.
    name_ok = qmd.name ==~ /[A-Za-z0-9][A-Za-z0-9_-]{0,59}\.qmd/
    stage = name_ok ? qmd.baseName : 'invalid_stage_name'
    args = task.ext.args ?: ''
    """
    # The task directory has the layout of the published tree: bundles in secondary/, primary
    # inputs in primary/, the notebook project in secondary/notebooks/. HOME, TMPDIR and the XDG
    # folders live at the task root under hidden names, so no visible folder changes while
    # Quarto walks the project.
    export HOME="\$PWD"
    export TMPDIR="\$PWD/.tmp"
    export XDG_CACHE_HOME="\$PWD/.cache"
    export XDG_DATA_HOME="\$PWD/.local/share"
    export XDG_RUNTIME_DIR="\$PWD/.run"
    mkdir -p "\$TMPDIR" "\$XDG_CACHE_HOME" "\$XDG_DATA_HOME" "\$XDG_RUNTIME_DIR"

    magic_fail() {
        echo "QUARTO_STAGE input error: \$*" >&2
        exit 1
    }
    # Regular expressions are matched byte by byte (C locale), so a character class never admits
    # a letter of another alphabet.
    magic_match() {
        local LC_ALL=C
        [[ "\$1" =~ \$2 ]]
    }
    magic_id_re='^[A-Za-z0-9_.-]{1,64}\$'
    magic_key_re='^[a-z][a-z0-9_]{0,39}\$'
    magic_value_re='^[A-Za-z0-9 _.,:()/+-]{0,120}\$'
    magic_number_re='^-?(0|[1-9][0-9]{0,17})([.][0-9]+)?\$'
    magic_bundle_re='^[A-Za-z0-9_-][A-Za-z0-9_.-]*[.][a-z][a-z0-9_]{0,63}\$'
    magic_file_re='^[A-Za-z0-9_.-]{1,200}\$'

    magic_name_ok='${name_ok}'
    [ "\$magic_name_ok" = true ] \\
        || magic_fail "the notebook must be named <stage>.qmd, with a stage name of 1 to 60 letters, digits, _ and -, starting with a letter or digit"
    stage='${stage}'
    analysis_id='${meta.id}'
    magic_match "\$analysis_id" "\$magic_id_re" || magic_fail "meta.id must match ^[A-Za-z0-9_.-]{1,64}\$"

    # Scalar parameters from ext.args: --key value pairs. Integers, decimals, true and false are
    # written as YAML scalars, everything else as a double-quoted string; every key is quoted,
    # because YAML 1.1 readers (R's yaml) read bare n, y, yes, no, on, off as Booleans.
    magic_reserved=' stage analysis_id bundles primary '
    magic_seen=' '
    magic_extra=''
    magic_stage_options() {
        local key value
        while [ "\$#" -gt 0 ]; do
            case "\$1" in
                --*) key="\${1#--}" ;;
                *) magic_fail "expected an option --<key>, got '\$1'" ;;
            esac
            [ "\$#" -ge 2 ] || magic_fail "option --\$key needs a value"
            magic_match "\$key" "\$magic_key_re" || magic_fail "option --\$key: a key must match ^[a-z][a-z0-9_]{0,39}\$"
            case "\$magic_reserved" in *" \$key "*) magic_fail "option --\$key: '\$key' is a reserved key of the params file" ;; esac
            case "\$magic_seen" in *" \$key "*) magic_fail "option --\$key is given twice" ;; esac
            magic_seen="\$magic_seen\$key "
            value="\$2"
            magic_match "\$value" "\$magic_value_re" || magic_fail "option --\$key may contain only letters, digits, spaces and _ . , : ( ) / + - (at most 120 characters)"
            if magic_match "\$value" "\$magic_number_re" || [ "\$value" = true ] || [ "\$value" = false ]; then
                magic_extra="\$magic_extra\\"\$key\\": \$value"\$'\\n'
            else
                magic_extra="\$magic_extra\\"\$key\\": \\"\$value\\""\$'\\n'
            fi
            shift 2
        done
    }
    magic_stage_options ${args}

    # Bundles: secondary/<prefix>.<module_key>/ with a manifest.json; the module key is the text
    # after the last dot and must be unique. Paths are relative to secondary/notebooks/.
    magic_bundles=''
    magic_keys=' '
    for b in secondary/*; do
        [ -e "\$b" ] || continue
        name="\${b#secondary/}"
        [ "\$name" != notebooks ] || magic_fail "a bundle directory may not be named notebooks"
        magic_match "\$name" "\$magic_bundle_re" || magic_fail "bundle \$name: the directory name must be <prefix>.<module_key> (letters, digits, _ . -)"
        [ -d "\$b" ] || magic_fail "bundle \$name is not a directory"
        [ -f "\$b/manifest.json" ] || magic_fail "bundle \$name has no manifest.json"
        key="\${name##*.}"
        case "\$magic_keys" in *" \$key "*) magic_fail "two bundles have the module key \$key (\$name and another)" ;; esac
        magic_keys="\$magic_keys\$key "
        magic_bundles="\$magic_bundles  \\"\$key\\": \\"../\$name\\""\$'\\n'
    done

    # Primary inputs, relative to secondary/notebooks/.
    magic_primary=''
    for f in primary/*; do
        [ -e "\$f" ] || continue
        name="\${f#primary/}"
        magic_match "\$name" "\$magic_file_re" || magic_fail "primary input \$name: names may contain only letters, digits, _ . -"
        magic_primary="\$magic_primary  - \\"../../primary/\$name\\""\$'\\n'
    done

    mkdir -p secondary/notebooks
    cp -L "\$stage.qmd" "secondary/notebooks/\$stage.qmd"
    # A project of its own, so Quarto looks no further up and stores the results in _freeze/.
    # It never sets embed-resources: with it, pandoc would fetch every resource the page names,
    # such as the CDN scripts Quarto adds for an HTML cell output, and this task has no network.
    # What matters here is the freeze entry, which records those tags unchanged; embedding
    # happens when the report is assembled.
    printf 'project:\\n  type: default\\nexecute:\\n  freeze: true\\n' > secondary/notebooks/_quarto.yml
    {
        printf '"stage": "%s"\\n' "\$stage"
        printf '"analysis_id": "%s"\\n' "\$analysis_id"
        if [ -n "\$magic_bundles" ]; then printf '"bundles":\\n%s' "\$magic_bundles"; else printf '"bundles": {}\\n'; fi
        if [ -n "\$magic_primary" ]; then printf '"primary":\\n%s' "\$magic_primary"; else printf '"primary": []\\n'; fi
        printf '%s' "\$magic_extra"
    } > "secondary/notebooks/\$stage.params.yml"

    # The notebook's front matter chooses the engine (knitr or a Jupyter kernel).
    ( cd secondary/notebooks && quarto render "\$stage.qmd" )
    [ -f "secondary/notebooks/_freeze/\$stage/execute-results/html.json" ] \\
        || magic_fail "the render of \$stage.qmd wrote no freeze entry (a notebook needs at least one code chunk)"

    {
        echo '"${task.process}":'
        echo "    quarto: \$(quarto --version)"
        if command -v Rscript >/dev/null 2>&1; then
            echo "    r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')"
            echo "    r-knitr: \$(Rscript -e 'cat(as.character(packageVersion("knitr")))')"
            echo "    r-rmarkdown: \$(Rscript -e 'cat(as.character(packageVersion("rmarkdown")))')"
        fi
        if command -v python3 >/dev/null 2>&1; then
            echo "    python: \$(python3 -c 'import platform; print(platform.python_version())')"
            echo "    ipykernel: \$(python3 -c 'from importlib.metadata import version; print(version("ipykernel"))')"
            echo "    nbclient: \$(python3 -c 'from importlib.metadata import version; print(version("nbclient"))')"
        fi
    } > versions.yml
    """

    stub:
    name_ok = qmd.name ==~ /[A-Za-z0-9][A-Za-z0-9_-]{0,59}\.qmd/
    stage = name_ok ? qmd.baseName : 'invalid_stage_name'
    args = task.ext.args ?: ''
    """
    mkdir -p "secondary/notebooks/_freeze/${stage}/execute-results"
    touch "secondary/notebooks/${stage}.qmd"
    touch "secondary/notebooks/${stage}.params.yml"
    touch "secondary/notebooks/_freeze/${stage}/execute-results/html.json"

    {
        echo '"${task.process}":'
        echo "    quarto: \$(quarto --version)"
        if command -v Rscript >/dev/null 2>&1; then
            echo "    r-base: \$(Rscript -e 'cat(paste(R.version[["major"]], R.version[["minor"]], sep = "."))')"
            echo "    r-knitr: \$(Rscript -e 'cat(as.character(packageVersion("knitr")))')"
            echo "    r-rmarkdown: \$(Rscript -e 'cat(as.character(packageVersion("rmarkdown")))')"
        fi
        if command -v python3 >/dev/null 2>&1; then
            echo "    python: \$(python3 -c 'import platform; print(platform.python_version())')"
            echo "    ipykernel: \$(python3 -c 'from importlib.metadata import version; print(version("ipykernel"))')"
            echo "    nbclient: \$(python3 -c 'from importlib.metadata import version; print(version("nbclient"))')"
        fi
    } > versions.yml
    """
}
