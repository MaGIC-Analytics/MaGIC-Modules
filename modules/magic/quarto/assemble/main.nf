process QUARTO_ASSEMBLE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-quarto-assemble:1.0.0"

    input:
    tuple val(meta), path(qmds, stageAs: '.magic_inputs/notebooks/*'), path(params_files, stageAs: '.magic_inputs/params/*'), path(freezes, stageAs: '.magic_inputs/freeze/*')
    path(theme, stageAs: '.magic_inputs/theme')

    output:
    tuple val(meta), path("secondary/report"), emit: report
    tuple val(meta), path("secondary/notebooks/_quarto.yml"), path("secondary/notebooks/index.qmd"), path("secondary/notebooks/jupytext.toml"), path("secondary/notebooks/_magic_theme"), emit: project
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    args = task.ext.args ?: ''
    """
    # HOME, TMPDIR and the XDG folders at the task root under hidden names; the inputs are staged
    # under the hidden .magic_inputs/ and copied with cp -L / cp -RL (never rendered through
    # symbolic links).
    export HOME="\$PWD"
    export TMPDIR="\$PWD/.tmp"
    export XDG_CACHE_HOME="\$PWD/.cache"
    export XDG_DATA_HOME="\$PWD/.local/share"
    export XDG_RUNTIME_DIR="\$PWD/.run"
    mkdir -p "\$TMPDIR" "\$XDG_CACHE_HOME" "\$XDG_DATA_HOME" "\$XDG_RUNTIME_DIR"

    magic_fail() {
        echo "QUARTO_ASSEMBLE input error: \$*" >&2
        exit 1
    }
    # Regular expressions are matched byte by byte (C locale).
    magic_match() {
        local LC_ALL=C
        [[ "\$1" =~ \$2 ]]
    }
    magic_text_re='^[A-Za-z0-9 _.,:()/+-]{0,120}\$'
    magic_id_re='^[A-Za-z0-9_.-]{1,64}\$'
    magic_stage_re='^[A-Za-z0-9][A-Za-z0-9_-]{0,59}\$'

    # Options from ext.args: --title and --subtitle only (the values go into YAML and HTML).
    magic_title='MaGIC analysis report'
    magic_subtitle=''
    magic_assemble_options() {
        while [ "\$#" -gt 0 ]; do
            case "\$1" in
                --title|--subtitle)
                    [ "\$#" -ge 2 ] || magic_fail "option \$1 needs a value"
                    magic_match "\$2" "\$magic_text_re" || magic_fail "option \$1 may contain only letters, digits, spaces and _ . , : ( ) / + - (at most 120 characters)"
                    if [ "\$1" = "--title" ]; then magic_title="\$2"; else magic_subtitle="\$2"; fi
                    shift 2
                    ;;
                *)
                    magic_fail "unknown option '\$1' (allowed: --title, --subtitle)"
                    ;;
            esac
        done
    }
    magic_assemble_options ${args}
    analysis_id='${meta.id}'
    magic_match "\$analysis_id" "\$magic_id_re" || magic_fail "meta.id must match ^[A-Za-z0-9_.-]{1,64}\$"

    # Stages: one <stage>.qmd each, with <stage>.params.yml and the freeze entry <stage>/.
    nb=secondary/notebooks
    mkdir -p "\$nb/_freeze"
    stages=()
    for q in .magic_inputs/notebooks/*; do
        [ -e "\$q" ] || continue
        name="\${q##*/}"
        stage="\${name%.qmd}"
        [ "\$name" != "\$stage" ] || magic_fail "notebook input \$name is not a .qmd file"
        magic_match "\$stage" "\$magic_stage_re" || magic_fail "stage name \$stage must match ^[A-Za-z0-9][A-Za-z0-9_-]{0,59}\$"
        [ "\$stage" != index ] || magic_fail "a stage may not be named index (the report's first page is index.qmd)"
        stages+=("\$stage")
    done
    [ "\${#stages[@]}" -gt 0 ] || magic_fail "no stage notebook given"
    mapfile -t stages < <(printf '%s\\n' "\${stages[@]}" | LC_ALL=C sort)
    magic_is_stage() {
        local s
        for s in "\${stages[@]}"; do [ "\$s" = "\$1" ] && return 0; done
        return 1
    }
    for f in .magic_inputs/params/*; do
        [ -e "\$f" ] || continue
        name="\${f##*/}"
        magic_is_stage "\${name%.params.yml}" && [ "\$name" != "\${name%.params.yml}" ] \\
            || magic_fail "params file \$name belongs to no stage notebook (expected <stage>.params.yml)"
    done
    for f in .magic_inputs/freeze/*; do
        [ -e "\$f" ] || continue
        magic_is_stage "\${f##*/}" || magic_fail "freeze entry \${f##*/} belongs to no stage notebook"
    done
    for s in "\${stages[@]}"; do
        [ -f ".magic_inputs/params/\$s.params.yml" ] || magic_fail "stage \$s has no params file \$s.params.yml"
        cp -L ".magic_inputs/notebooks/\$s.qmd" ".magic_inputs/params/\$s.params.yml" "\$nb/"
        if [ -d ".magic_inputs/freeze/\$s" ]; then cp -RL ".magic_inputs/freeze/\$s" "\$nb/_freeze/"; fi
    done

    # Hash guard. With freeze: true Quarto renders an edited source with its old results and no
    # warning, and tries to execute a stage that has no freeze entry; neither may pass.
    for s in "\${stages[@]}"; do
        j="\$nb/_freeze/\$s/execute-results/html.json"
        [ -f "\$j" ] || magic_fail "stage \$s has no freeze entry (_freeze/\$s/execute-results/html.json); render the stage first"
        frozen="\$(jq -r '.hash // empty' "\$j")" || magic_fail "stage \$s: the freeze entry is not valid JSON"
        actual="\$(md5sum "\$nb/\$s.qmd" | cut -d' ' -f1)"
        [ -n "\$frozen" ] && [ "\$frozen" = "\$actual" ] \\
            || magic_fail "stage \$s: \$s.qmd (md5 \$actual) is not the source its frozen results were rendered from (hash \$frozen); render the stage again"
    done

    # Theme: everything _quarto.yml refers to, in a folder Quarto does not treat as content.
    cp -RL .magic_inputs/theme "\$nb/_magic_theme"
    for f in magic-light.scss magic-dark.scss fonts.css MaGIC_Logo_KO.svg MaGIC_Icon_0f344c.svg; do
        [ -f "\$nb/_magic_theme/\$f" ] || magic_fail "the theme folder has no \$f"
    done

    # Project file: the pages are index.qmd and the stages in name order, nothing else.
    {
        printf 'project:\\n  type: website\\n  output-dir: ../report\\n  render:\\n    - index.qmd\\n'
        for s in "\${stages[@]}"; do printf '    - %s.qmd\\n' "\$s"; done
        printf 'execute:\\n  freeze: true\\n'
        printf 'website:\\n  title: "%s"\\n  search: false\\n' "\$magic_title"
        printf '  favicon: _magic_theme/MaGIC_Icon_0f344c.svg\\n'
        printf '  navbar:\\n    logo: _magic_theme/MaGIC_Logo_KO.svg\\n    logo-alt: MaGIC\\n    left:\\n'
        printf '      - href: index.qmd\\n        text: Overview\\n'
        for s in "\${stages[@]}"; do printf '      - %s.qmd\\n' "\$s"; done
        printf '  page-footer:\\n'
        printf '%s\\n' "    center: '[]{.magic-lockup role=\\"img\\" aria-label=\\"MaGIC, Molecular and Genomics Informatics Core\\"}'"
        printf 'format:\\n  html:\\n    embed-resources: true\\n    code-fold: true\\n'
        printf '    theme:\\n      light: [default, _magic_theme/magic-light.scss]\\n      dark: [slate, _magic_theme/magic-dark.scss]\\n'
        printf '    respect-user-color-scheme: true\\n    css: _magic_theme/fonts.css\\n'
    } > "\$nb/_quarto.yml"

    # Overview page: no code. The introduction is the one block meant for editing.
    {
        printf -- '---\\ntitle: "%s"\\n' "\$magic_title"
        if [ -n "\$magic_subtitle" ]; then printf 'subtitle: "%s"\\n' "\$magic_subtitle"; fi
        printf -- '---\\n\\n'
        printf '::: {.magic-analysis data-magic-analysis-id="%s"}\\n' "\$analysis_id"
        printf 'Analysis [%s]{.magic-analysis-id}\\n:::\\n\\n' "\$analysis_id"
        printf '<!-- Introduction: edit the text inside the block below, then render the project again. -->\\n\\n'
        printf '::: {.magic-text data-magic-text="introduction"}\\n'
        printf 'Each page of this report is one stage of the analysis: the code of the stage, folded under "Code", and the results it produced when the stage was run. The notebooks beside this page can be opened, run and extended in JupyterLab.\\n'
        printf ':::\\n\\n## Stages\\n\\n'
        for s in "\${stages[@]}"; do printf -- '- [%s](%s.qmd){data-magic-stage="%s"}\\n' "\$s" "\$s" "\$s"; done
    } > "\$nb/index.qmd"

    # Jupytext keeps the front matter of the notebooks stable when they are saved in JupyterLab.
    printf 'notebook_metadata_filter = "-all,kernelspec,jupytext.text_representation.extension,jupytext.text_representation.format_name"\\n' > "\$nb/jupytext.toml"

    ( cd "\$nb" && quarto render )

    # Quarto writes site_libs/ and search.json even with search off and embedded resources. No
    # page may refer to them; then they are removed and the report holds HTML pages only.
    for f in secondary/report/*.html; do
        if grep -q -F -e 'site_libs/' -e 'search.json' "\$f"; then
            magic_fail "page \${f##*/} refers to site_libs/ or search.json"
        fi
    done
    rm -rf secondary/report/site_libs secondary/report/search.json
    for p in index "\${stages[@]}"; do
        [ -s "secondary/report/\$p.html" ] || magic_fail "the render wrote no page \$p.html"
    done
    extra="\$(find secondary/report -mindepth 1 \\( -type d -o ! -name '*.html' \\) -print)"
    [ -z "\$extra" ] || magic_fail "the report folder holds more than HTML pages: \$extra"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        jq: \$(jq --version | sed 's/^jq-//')
    END_VERSIONS
    """

    stub:
    args = task.ext.args ?: ''
    """
    mkdir -p secondary/report secondary/notebooks/_magic_theme
    touch secondary/report/index.html
    touch secondary/notebooks/_quarto.yml secondary/notebooks/index.qmd secondary/notebooks/jupytext.toml

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        jq: \$(jq --version | sed 's/^jq-//')
    END_VERSIONS
    """
}
