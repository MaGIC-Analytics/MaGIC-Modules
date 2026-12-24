process QUARTO_ASSEMBLE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/magic-analytics/magic-quarto-assemble:1.0.0"

    input:
    tuple val(meta), path(qmds, stageAs: '.magic_inputs/notebooks/*'), path(params_files, stageAs: '.magic_inputs/params/*'), path(freezes, stageAs: '.magic_inputs/freeze/*')
    path(theme, stageAs: '.magic_inputs/theme')
    path(shared, stageAs: '.magic_inputs/shared/*')

    output:
    tuple val(meta), path("secondary/report"), emit: report
    tuple val(meta), path("secondary/notebooks/_quarto.yml"), path("secondary/notebooks/index.qmd"), path("secondary/notebooks/jupytext.toml"), path("secondary/notebooks/_magic_theme"), emit: project
    tuple val(meta), path("secondary/notebooks/${shared_files}"), emit: shared, optional: true
    path "versions.yml", emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    args = task.ext.args ?: ''
    // The shared files are emitted by name (one name, or a {a,b} pattern for several). A name
    // outside the allowed form is never written into the output pattern (the script then stops
    // with a message).
    shared_names = (shared instanceof java.nio.file.Path ? [shared] : shared.collect { f -> f }).collect { f -> f.name.tokenize('/')[-1] }
    shared_files = !(shared_names && shared_names.every { n -> n ==~ /[A-Za-z0-9][A-Za-z0-9_.-]{0,199}/ }) ? '.magic_no_shared_files' :
        shared_names.size() == 1 ? shared_names[0] : "{${shared_names.join(',')}}"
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
    magic_shared_re='^[A-Za-z0-9][A-Za-z0-9_.-]{0,199}\$'
    magic_md5_line_re='^[0-9a-f]{32}  [A-Za-z0-9][A-Za-z0-9_.-]{0,199}\$'

    # Options from ext.args: --title, --subtitle (the values go into YAML and HTML),
    # --landing <stage> (the stage whose page index.html shows) and --menu, repeatable
    # ("<Label>=<stage>[,<stage>...]", a navbar dropdown holding those stages).
    magic_title='MaGIC analysis report'
    magic_subtitle=''
    magic_landing=''
    magic_menus=()
    magic_assemble_options() {
        while [ "\$#" -gt 0 ]; do
            case "\$1" in
                --title|--subtitle)
                    [ "\$#" -ge 2 ] || magic_fail "option \$1 needs a value"
                    magic_match "\$2" "\$magic_text_re" || magic_fail "option \$1 may contain only letters, digits, spaces and _ . , : ( ) / + - (at most 120 characters)"
                    if [ "\$1" = "--title" ]; then magic_title="\$2"; else magic_subtitle="\$2"; fi
                    shift 2
                    ;;
                --landing)
                    [ "\$#" -ge 2 ] || magic_fail "option \$1 needs a value"
                    magic_match "\$2" "\$magic_stage_re" || magic_fail "option --landing must name a stage (^[A-Za-z0-9][A-Za-z0-9_-]{0,59}\$)"
                    magic_landing="\$2"
                    shift 2
                    ;;
                --menu)
                    [ "\$#" -ge 2 ] || magic_fail "option \$1 needs a value"
                    magic_menus+=("\$2")
                    shift 2
                    ;;
                *)
                    magic_fail "unknown option '\$1' (allowed: --title, --subtitle, --landing, --menu)"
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
    if [ -n "\$magic_landing" ]; then
        magic_is_stage "\$magic_landing" || magic_fail "option --landing \$magic_landing names no stage notebook (stages: \${stages[*]})"
    fi

    # Menus: each --menu is a label (the characters of the --title rule, 1 to 24, not only
    # spaces) and one or more given stages, none of them the landing stage. A stage belongs to
    # one menu at most, and no two menus share a label. A menu takes the navbar position of its
    # first stage in name order and lists its stages in name order; other stages stay top-level.
    magic_menu_label_re='^[A-Za-z0-9 _.,:()/+-]{1,24}\$'
    magic_menu_labels=()
    magic_menu_members=0
    declare -A magic_menu_of
    for m in "\${magic_menus[@]}"; do
        [[ "\$m" == *=* ]] || magic_fail "option --menu '\${m:0:80}' must be <Label>=<stage>[,<stage>...]"
        label="\${m%%=*}"
        list="\${m#*=}"
        { magic_match "\$label" "\$magic_menu_label_re" && [[ "\$label" == *[![:space:]]* ]]; } \\
            || magic_fail "option --menu: the label '\${label:0:80}' must be 1 to 24 letters, digits, spaces and _ . , : ( ) / + - (not only spaces)"
        n="\${#magic_menu_labels[@]}"
        for l in "\${magic_menu_labels[@]}"; do
            [ "\$l" != "\$label" ] || magic_fail "option --menu: two menus have the label '\$label'"
        done
        [ -n "\$list" ] || magic_fail "option --menu: the menu '\$label' names no stage"
        [[ ",\$list," != *,,* ]] || magic_fail "option --menu: the menu '\$label' has an empty stage name in '\${list:0:200}'"
        IFS=, read -r -a members <<< "\$list"
        for s in "\${members[@]}"; do
            magic_match "\$s" "\$magic_stage_re" || magic_fail "option --menu: the menu '\$label' names '\${s:0:80}', which is not a stage name (^[A-Za-z0-9][A-Za-z0-9_-]{0,59}\$)"
            magic_is_stage "\$s" || magic_fail "option --menu: the menu '\$label' names \$s, which is no stage notebook (stages: \${stages[*]})"
            [ "\$s" != "\$magic_landing" ] || magic_fail "option --menu: the menu '\$label' holds the landing stage \$s, which stays a top-level entry"
            if [ -n "\${magic_menu_of[\$s]+x}" ]; then
                if [ "\${magic_menu_of[\$s]}" = "\$n" ]; then magic_fail "option --menu: the menu '\$label' names the stage \$s twice"; fi
                magic_fail "option --menu: the stage \$s is in two menus, '\${magic_menu_labels[\${magic_menu_of[\$s]}]}' and '\$label'"
            fi
            magic_menu_of[\$s]="\$n"
            magic_menu_members=\$(( magic_menu_members + 1 ))
        done
        magic_menu_labels+=("\$label")
    done
    # The navbar's top-level entries: the overview (without a landing stage), the stages in no
    # menu and the menus. More than eight may wrap the navbar and clip the logo at narrower
    # widths: the report is still assembled, with a warning.
    magic_top=\$(( \${#stages[@]} - magic_menu_members + \${#magic_menu_labels[@]} ))
    if [ -z "\$magic_landing" ]; then magic_top=\$(( magic_top + 1 )); fi
    if [ "\$magic_top" -gt 8 ]; then
        echo "QUARTO_ASSEMBLE warning: the navbar has \$magic_top top-level entries (more than 8); the report is assembled as given, but the navbar may wrap and clip the logo at narrower widths: group more stages with --menu" >&2
    fi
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

    # Shared files: the files the stages read from beside their notebooks, published here once.
    # The same names are refused as by QUARTO_STAGE: none may replace a file of the project or
    # be rendered as a page.
    shopt -s dotglob nullglob
    magic_shared_given=(.magic_inputs/shared/*)
    shopt -u dotglob nullglob
    magic_shared=()
    for f in "\${magic_shared_given[@]}"; do
        name="\${f##*/}"
        magic_match "\$name" "\$magic_shared_re" \\
            || magic_fail "shared file \$name: a name must start with a letter or digit and contain only letters, digits, _ . - (at most 200 characters)"
        [ -f "\$f" ] || magic_fail "shared file \$name is not a file"
        case "\${name,,}" in
            *.qmd|*.ipynb|*.md|*.html) magic_fail "shared file \$name: a .qmd, .ipynb, .md or .html file would be rendered as a page" ;;
            *.params.yml) magic_fail "shared file \$name would replace the params file of a stage" ;;
            jupytext.toml) magic_fail "shared file \$name would replace a file of the notebook project" ;;
        esac
        cp -L "\$f" "\$nb/\$name"
        magic_shared+=("\$name")
    done

    # Stale guard. With freeze: true Quarto renders an edited source with its old results and no
    # warning, and tries to execute a stage that has no freeze entry; neither may pass. Nor may a
    # stage rendered with other versions of the shared files: every file its record
    # (_freeze/<stage>/magic_shared.md5) names must be a shared file of this report with the
    # same md5. A stage without a record (a freeze made before records were written) passes only
    # when the report has no shared files.
    magic_shared_md5() {
        local n
        for n in "\${magic_shared[@]}"; do
            if [ "\$n" = "\$1" ]; then md5sum "\$nb/\$n" | cut -d' ' -f1; return 0; fi
        done
        return 1
    }
    # Every stale stage is named (once per reason) before the task fails.
    magic_stale=()
    for s in "\${stages[@]}"; do
        j="\$nb/_freeze/\$s/execute-results/html.json"
        if [ ! -f "\$j" ]; then
            magic_stale+=("stage \$s has no freeze entry (_freeze/\$s/execute-results/html.json); render the stage first")
            continue
        fi
        frozen="\$(jq -r '.hash // empty' "\$j")" || magic_fail "stage \$s: the freeze entry is not valid JSON"
        actual="\$(md5sum "\$nb/\$s.qmd" | cut -d' ' -f1)"
        if [ -z "\$frozen" ] || [ "\$frozen" != "\$actual" ]; then
            magic_stale+=("stage \$s: \$s.qmd (md5 \$actual) is not the source its frozen results were rendered from (hash \$frozen); render the stage again")
        fi
        record="\$nb/_freeze/\$s/magic_shared.md5"
        if [ ! -f "\$record" ]; then
            if [ "\${#magic_shared[@]}" -gt 0 ]; then
                magic_stale+=("stage \$s: its freeze entry has no record of the shared files it was rendered with (_freeze/\$s/magic_shared.md5); render the stage again")
            fi
            continue
        fi
        while IFS= read -r line || [ -n "\$line" ]; do
            if ! magic_match "\$line" "\$magic_md5_line_re"; then
                magic_stale+=("stage \$s: _freeze/\$s/magic_shared.md5 is not a record of shared files (line '\${line:0:80}'); render the stage again")
                break
            fi
            want="\${line%%  *}"
            name="\${line#*  }"
            if ! have="\$(magic_shared_md5 "\$name")"; then
                magic_stale+=("stage \$s: it was rendered with the shared file \$name, which this report does not have; render the stage again with the report's shared files")
            elif [ "\$have" != "\$want" ]; then
                magic_stale+=("stage \$s: the shared file \$name (md5 \$have) is not the file the stage was rendered with (md5 \$want); render the stage again")
            fi
        done < "\$record"
    done
    if [ "\${#magic_stale[@]}" -gt 0 ]; then
        for m in "\${magic_stale[@]}"; do echo "QUARTO_ASSEMBLE input error: \$m" >&2; done
        exit 1
    fi

    # Theme: everything _quarto.yml refers to, in a folder Quarto does not treat as content.
    cp -RL .magic_inputs/theme "\$nb/_magic_theme"
    for f in rebuild_report.sh vendor/require.min.js vendor/jquery.min.js magic-light.scss magic-dark.scss fonts.css magic-pages.css magic-pages.html MaGIC_Logo_KO.svg MaGIC_Icon_0f344c.svg; do
        [ -f "\$nb/_magic_theme/\$f" ] || magic_fail "the theme folder has no \$f"
    done
    if [ "\${#magic_menu_labels[@]}" -gt 0 ]; then
        for f in magic-menus.css magic-menus.html; do
            [ -f "\$nb/_magic_theme/\$f" ] || magic_fail "the theme folder has no \$f (needed with --menu)"
        done
    fi

    # Page titles: the title: of each notebook's front matter when it is a plain line of allowed
    # characters (the --title rule), else the stage name. Written into Markdown and HTML with
    # underscores as entities, so that no title turns into emphasis.
    magic_title_of() {
        local line t=''
        {
            IFS= read -r line || true
            if [ "\$line" = '---' ]; then
                while IFS= read -r line; do
                    if [ "\$line" = '---' ] || [ "\$line" = '...' ]; then break; fi
                    case "\$line" in title:*) t="\${line#title:}"; break ;; esac
                done
            fi
        } < "\$nb/\$1.qmd"
        t="\${t#"\${t%%[![:space:]]*}"}"
        t="\${t%"\${t##*[![:space:]]}"}"
        if [ "\${#t}" -ge 2 ] && { [[ "\$t" == \\"*\\" ]] || [[ "\$t" == \\'*\\' ]]; }; then t="\${t:1:\${#t}-2}"; fi
        if [ -n "\$t" ] && magic_match "\$t" "\$magic_text_re"; then printf '%s' "\$t"; else printf '%s' "\$1"; fi
    }
    declare -A magic_page_title
    magic_underscore='&#95;'
    for s in "\${stages[@]}"; do
        t="\$(magic_title_of "\$s")"
        magic_page_title[\$s]="\${t//_/"\$magic_underscore"}"
    done

    # Footer of every page: the lock-up and the site map, a native <details> element listing
    # the pages by title. The rebuild script marks each page's own entry (aria-current="page").
    magic_sitemap='<details class="magic-sitemap" data-magic-sitemap><summary>Pages</summary><ul>'
    if [ -z "\$magic_landing" ]; then
        magic_sitemap="\$magic_sitemap<li><a href=\\"./index.html\\" data-magic-sitemap-page=\\"index\\">Overview</a></li>"
    fi
    for s in "\${stages[@]}"; do
        magic_sitemap="\$magic_sitemap<li><a href=\\"./\$s.html\\" data-magic-sitemap-page=\\"\$s\\">\${magic_page_title[\$s]}</a></li>"
    done
    magic_sitemap="\$magic_sitemap</ul></details>"

    # Project file: the pages are index.qmd (unless a landing stage takes its place) and the
    # stages in name order, nothing else. With --landing, magic-landing names the stage whose
    # page the rebuild script copies to index.html, and the navbar has no overview entry.
    {
        printf 'project:\\n  type: website\\n  output-dir: ../report\\n  render:\\n'
        if [ -z "\$magic_landing" ]; then printf '    - index.qmd\\n'; fi
        for s in "\${stages[@]}"; do printf '    - %s.qmd\\n' "\$s"; done
        if [ -n "\$magic_landing" ]; then printf 'magic-landing: %s\\n' "\$magic_landing"; fi
        printf 'execute:\\n  freeze: true\\n  plotly-connected: false\\n'
        printf 'website:\\n  title: "%s"\\n  search: false\\n' "\$magic_title"
        printf '  favicon: _magic_theme/MaGIC_Icon_0f344c.svg\\n'
        printf '  navbar:\\n    logo: _magic_theme/MaGIC_Logo_KO.svg\\n    logo-alt: MaGIC\\n    left:\\n'
        if [ -z "\$magic_landing" ]; then printf '      - href: index.qmd\\n        text: Overview\\n'; fi
        # A menu is written where its first stage (in name order) stands, holding its stages in
        # name order; Quarto lists each under its page title.
        declare -A magic_menu_done
        for s in "\${stages[@]}"; do
            if [ -z "\${magic_menu_of[\$s]+x}" ]; then printf '      - %s.qmd\\n' "\$s"; continue; fi
            n="\${magic_menu_of[\$s]}"
            [ -z "\${magic_menu_done[\$n]+x}" ] || continue
            magic_menu_done[\$n]=1
            printf '      - text: "%s"\\n        menu:\\n' "\${magic_menu_labels[\$n]}"
            for t in "\${stages[@]}"; do
                if [ "\${magic_menu_of[\$t]-}" = "\$n" ]; then printf '          - %s.qmd\\n' "\$t"; fi
            done
        done
        printf '  page-footer:\\n'
        printf "    center: '<div class=\\"magic-footer\\"><span class=\\"magic-lockup\\" role=\\"img\\" aria-label=\\"MaGIC, Molecular and Genomics Informatics Core\\"></span>%s</div>'\\n" "\$magic_sitemap"
        printf 'format:\\n  html:\\n    embed-resources: true\\n    code-fold: true\\n    code-tools: true\\n'
        printf '    toc: true\\n    toc-depth: 2\\n'
        printf '    theme:\\n      light: [default, _magic_theme/magic-light.scss]\\n      dark: [slate, _magic_theme/magic-dark.scss]\\n'
        printf '    respect-user-color-scheme: true\\n'
        printf '    css:\\n      - _magic_theme/fonts.css\\n      - _magic_theme/magic-pages.css\\n'
        if [ "\${#magic_menu_labels[@]}" -eq 0 ]; then
            printf '    include-after-body: _magic_theme/magic-pages.html\\n'
        else
            # With menus: the styles of the navbar dropdowns, and the menu script that marks the
            # open page in its menu and carries the cell type chosen on a page to the others.
            printf '      - _magic_theme/magic-menus.css\\n'
            printf '    include-after-body:\\n      - _magic_theme/magic-pages.html\\n      - _magic_theme/magic-menus.html\\n'
        fi
    } > "\$nb/_quarto.yml"

    # Overview page: no code. The introduction is the one block meant for editing. With a
    # landing stage it is written but not rendered (index.html is the landing stage's page).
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
        for s in "\${stages[@]}"; do printf -- '- [%s](%s.qmd){data-magic-stage="%s"}\\n' "\${magic_page_title[\$s]}" "\$s" "\$s"; done
    } > "\$nb/index.qmd"

    # Jupytext keeps the front matter of the notebooks stable when they are saved in JupyterLab.
    printf 'notebook_metadata_filter = "-all,kernelspec,jupytext.text_representation.extension,jupytext.text_representation.format_name"\\n' > "\$nb/jupytext.toml"

    # The rebuild script of the theme folder: vendored scripts in place of the CDN tags of HTML
    # cell outputs, the whole-project render, the clean-up of the report folder, the landing
    # page and the site map, and the self-containment check of every page. The same published
    # file rebuilds the report later.
    ( cd "\$nb" && bash _magic_theme/rebuild_report.sh )
    for p in index "\${stages[@]}"; do
        [ -s "secondary/report/\$p.html" ] || magic_fail "the render wrote no page \$p.html"
    done
    for n in "\${magic_shared[@]}"; do
        [ ! -e "secondary/report/\$n" ] || magic_fail "the shared file \$n was written into the report"
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        jq: \$(jq --version | sed 's/^jq-//')
    END_VERSIONS
    """

    stub:
    args = task.ext.args ?: ''
    shared_names = (shared instanceof java.nio.file.Path ? [shared] : shared.collect { f -> f }).collect { f -> f.name.tokenize('/')[-1] }
    shared_files = !(shared_names && shared_names.every { n -> n ==~ /[A-Za-z0-9][A-Za-z0-9_.-]{0,199}/ }) ? '.magic_no_shared_files' :
        shared_names.size() == 1 ? shared_names[0] : "{${shared_names.join(',')}}"
    """
    mkdir -p secondary/report secondary/notebooks/_magic_theme
    touch secondary/report/index.html
    touch secondary/notebooks/_quarto.yml secondary/notebooks/index.qmd secondary/notebooks/jupytext.toml
    for f in ${shared_files == '.magic_no_shared_files' ? '' : shared_names.join(' ')}; do
        touch "secondary/notebooks/\$f"
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        jq: \$(jq --version | sed 's/^jq-//')
    END_VERSIONS
    """
}
