process CELLRANGER_COUNT {
    tag "${meta.id}"
    label 'process_high'

    // Local vendor image: built from the release archive on the machine that runs it and
    // never pulled from a registry.
    container "ghcr.io/magic-analytics/cellranger:11.0.0-1"

    input:
    tuple val(meta), val(modalities), path(fastq_1, stageAs: 'input/r1_???/*'), path(fastq_2, stageAs: 'input/r2_???/*'), path(feature_ref, stageAs: 'input/feature_ref/*'), path(samples, stageAs: 'input/samples/*')
    path reference
    path probe_set, stageAs: 'input/probe_set/*'
    path vdj_reference, stageAs: 'input/vdj_reference/*'
    val create_bam

    output:
    tuple val(meta), path("${prefix}.raw_feature_bc_matrix.h5")     , emit: raw_h5
    tuple val(meta), path("${prefix}.filtered_feature_bc_matrix.h5"), emit: filtered_h5
    tuple val(meta), path("${prefix}*.metrics_summary.csv")         , emit: metrics_summary
    tuple val(meta), path("${prefix}*.html")                        , emit: web_summary
    tuple val(meta), path("${prefix}*.bam"), path("${prefix}*.bam.{bai,csi}"), emit: bam, optional: true
    tuple val(meta), path("${prefix}.metrics.json")                 , emit: metrics
    path "versions.yml"                                             , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("CELLRANGER_COUNT runs only in the Cell Ranger container image; conda and mamba are not supported.")
    }
    prefix = task.ext.prefix ?: "${meta.id}"
    prep = cellrangerCountPrepare(meta, modalities, fastq_1, fastq_2, feature_ref, samples, probe_set, vdj_reference, create_bam, task.ext.args ?: '') +
        [localmem: task.memory ? "--localmem ${task.memory.toGiga()}" : '']
    template 'cellranger_count.sh'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    prep = cellrangerCountPrepare(meta, modalities, fastq_1, fastq_2, feature_ref, samples, probe_set, vdj_reference, create_bam, task.ext.args ?: '')
    // the stub runs in any image, so the version is the one of the module's container
    def version = '11.0.0'
    def detected = prep.forced ? prep.declared.replaceAll(/_v[0-9]+$/, '') : (prep.declared == 'auto' ? '10x_3p' : prep.declared)
    def bam = prep.create_bam ? "touch ${prefix}.bam ${prefix}.bam.bai" : ''
    """
    ${prep.refusal ? "printf '%s\\n' ${prep.refusal_quoted} >&2; exit 64" : ''}

    touch ${prefix}.raw_feature_bc_matrix.h5 ${prefix}.filtered_feature_bc_matrix.h5 ${prefix}.web_summary.html
    printf 'Category,Library Type,Grouped By,Group Name,Metric Name,Metric Value\\n' > ${prefix}.metrics_summary.csv
    ${bam}
    cat <<-END_METRICS > ${prefix}.metrics.json
    {
      "capture_id": "${meta.id}",
      "source": "cellranger",
      "cellranger_version": "${version}",
      "chemistry_declared": "${prep.declared}",
      "chemistry_forced": ${prep.forced ? "\"${prep.forced}\"" : 'null'},
      "chemistry_detected": "${detected}",
      "chemistry_description": null,
      "min_valid_barcodes": ${prep.floor ?: 'null'},
      "alignment": {},
      "cell_calling": {}
    }
    END_METRICS

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cellranger: ${version}
    END_VERSIONS
    """
}

// Everything the task decides before Cell Ranger starts, shared by the script and the stub:
// the refusal sentence (or null), the chemistry, the config entries and the FASTQ links.
def cellrangerCountPrepare(meta, modalities, fastq_1, fastq_2, feature_ref, samples, probe_set, vdj_reference, create_bam, String args) {
    // vendor names of the versioned values, as Cell Ranger 11.0.0 defines them in
    // lib/python/cellranger/chemistry_defs.json (the gene-expression definitions; 5' as R2-only)
    def forced_names = [
        '10x_3p_v2': 'SC3Pv2',
        '10x_3p_v3': 'SC3Pv3-polyA',
        '10x_3p_v4': 'SC3Pv4-polyA',
        '10x_5p_v2': 'SC5P-R2',
        '10x_5p_v3': 'SC5P-R2-v3',
    ]
    def detected_values = ['auto', '10x_3p', '10x_5p']
    // pipeline options of `cellranger count`; every other ext.args option is a
    // [gene-expression] entry of the config. --disable-ui is always given by the script (Cell
    // Ranger must never open a TCP port on a compute node): a --disable-ui in ext.args is
    // dropped, and --uiport is refused.
    def cli_flags = ['nopreflight', 'noexit']
    def cli_valued = ['jobmode', 'localvmem', 'mempercore', 'maxjobs', 'jobinterval', 'overrides']
    def module_keys = ['create-bam', 'skip-cell-annotation', 'reference', 'probe-set', 'localcores', 'localmem', 'id', 'config', 'csv', 'uiport']
    // the module's own option, never passed to Cell Ranger: the lowest valid-barcode fraction
    // accepted under a forced chemistry (0 turns the check off)
    def floor_key = 'min-valid-barcodes'
    def feature_types = [gex: 'Gene Expression', csp: 'Antibody Capture', hto: 'Antibody Capture', vdj_t: 'VDJ-T', vdj_b: 'VDJ-B']

    def capture = meta.id
    def refusals = []
    def r1 = [fastq_1].flatten().findAll { f -> f }
    def r2 = [fastq_2].flatten().findAll { f -> f }
    def mods = [modalities].flatten().findAll { m -> m != null }.collect { m -> m.toString() }

    // ext.args: --key value pairs (or --key=value); the CLI flags above take no value
    def tokens = args.trim() ? args.trim().split(/\s+/) as List : []
    def state = [chemistry: 'auto', floor: 0.5, skip: false, stop: false]
    def config = []
    def cli = []
    def seen = [] as Set
    def refuse = { String sentence ->
        refusals << sentence
        state.stop = true
    }
    tokens.eachWithIndex { tok, idx ->
        if (state.stop || state.skip) {
            state.skip = false
            return
        }
        if (!tok.startsWith('--') || tok.length() < 3) {
            refuse.call("Capture ${capture}: ext.args must be --key value pairs; '${tok}' is not one.")
            return
        }
        def key = tok.substring(2)
        def value = null
        if (key.contains('=')) {
            value = key.substring(key.indexOf('=') + 1)
            key = key.substring(0, key.indexOf('='))
        }
        if (key == 'disable-ui' && value == null) {
            return
        }
        if (key in cli_flags || key == 'disable-ui') {
            if (value != null) {
                refuse.call("Capture ${capture}: --${key} takes no value.")
            } else {
                cli << "--${key}"
            }
            return
        }
        if (value == null) {
            if (idx + 1 >= tokens.size() || tokens[idx + 1].startsWith('--')) {
                refuse.call("Capture ${capture}: ext.args option --${key} has no value.")
                return
            }
            value = tokens[idx + 1]
            state.skip = true
        }
        if (key in seen) {
            refuse.call("Capture ${capture}: ext.args gives --${key} twice.")
        } else if (key in module_keys) {
            refuse.call("Capture ${capture}: --${key} is set by the module and cannot be given in ext.args.")
        } else if (key == 'chemistry') {
            state.chemistry = value
        } else if (key == floor_key) {
            def floor = value.isBigDecimal() ? value.toBigDecimal() : null
            if (floor == null || floor < 0 || floor > 1) {
                refuse.call("Capture ${capture}: --${floor_key} must be a number from 0 to 1, not '${value}'.")
            } else {
                state.floor = floor
            }
        } else if (key in cli_valued) {
            cli << "--${key} ${value}"
        } else if (value.contains(',') || value.contains("'") || value.contains('"')) {
            refuse.call("Capture ${capture}: the value of --${key} holds a comma or a quote, which the config CSV cannot carry.")
        } else {
            config << [key, value]
        }
        seen << key
    }
    def chemistry = state.chemistry

    // chemistry
    def forced = null
    if (forced_names.containsKey(chemistry)) {
        forced = forced_names[chemistry]
    } else if (chemistry == '10x_flex') {
        refusals << "Capture ${capture}: chemistry 10x_flex is not supported yet by this module (it needs a probe set)."
    } else if (chemistry.startsWith('parse_')) {
        refusals << "Capture ${capture}: chemistry ${chemistry} is a Parse chemistry, which Cell Ranger does not process."
    } else if (!(chemistry in detected_values)) {
        refusals << "Capture ${capture}: unknown chemistry '${chemistry}'; expected one of ${(detected_values + forced_names.keySet()).join(', ')}."
    }

    // create-bam: a Boolean, or its text
    def bam_text = create_bam?.toString()
    if (!(bam_text in ['true', 'false'])) {
        refusals << "Capture ${capture}: create_bam must be true or false, not '${bam_text}'."
    }

    // libraries: one modality, one read 1 and one read 2 per lane
    if (r1.isEmpty()) {
        refusals << "Capture ${capture}: no FASTQ files were given."
    } else if (r1.size() != r2.size() || r1.size() != mods.size()) {
        refusals << "Capture ${capture}: ${mods.size()} modalities for ${r1.size()} read-1 and ${r2.size()} read-2 files; each lane needs one modality, one read 1 and one read 2."
    }
    def unknown = mods.findAll { m -> !feature_types.containsKey(m) }.unique()
    if (unknown) {
        refusals << "Capture ${capture}: unknown library modality ${unknown.join(', ')}; expected one of ${feature_types.keySet().join(', ')}."
    }
    def other = mods.findAll { m -> feature_types.containsKey(m) && m != 'gex' }.unique()
    if (other) {
        refusals << "Capture ${capture}: ${other.join(' and ')} libraries are not supported yet; this module runs one gene-expression library per capture."
    }
    if ([feature_ref].flatten().findAll { f -> f }) {
        refusals << "Capture ${capture}: a feature reference is not supported yet; this module runs one gene-expression library per capture."
    }
    if ([samples].flatten().findAll { f -> f }) {
        refusals << "Capture ${capture}: a sample definition for a pool is not supported yet; this module runs single-sample captures."
    }
    if ([probe_set].flatten().findAll { f -> f }) {
        refusals << "Capture ${capture}: a probe set is not supported yet; this module runs gene-expression libraries without probes."
    }
    if ([vdj_reference].flatten().findAll { f -> f }) {
        refusals << "Capture ${capture}: a V(D)J reference is not supported yet; this module runs one gene-expression library per capture."
    }

    // Cell Ranger's run and FASTQ names allow [A-Za-z0-9_-] only
    def run_id = capture.toString().replaceAll(/[^A-Za-z0-9_-]/, '_')
    def links = []
    def libraries = []
    if (!refusals) {
        def lane = [:]
        mods.eachWithIndex { m, k ->
            def fastq_id = "${run_id}_${m}"
            if (!(fastq_id in libraries.collect { lib -> lib[0] })) {
                libraries << [fastq_id, "fastq/${m}", feature_types[m]]
            }
            lane[m] = (lane[m] ?: 0) + 1
            def n = String.format('%03d', lane[m])
            [[r1[k], 'R1'], [r2[k], 'R2']].each { f, read ->
                def name = f.name
                def ext = name.endsWith('.zst') ? '.fastq.zst' : (name.endsWith('.gz') ? '.fastq.gz' : '.fastq')
                links << "ln -s ../../${f} fastq/${m}/${fastq_id}_S1_L${n}_${read}_001${ext}"
            }
        }
    }

    def refusal = refusals ? refusals[0] : null
    return [
        refusal       : refusal,
        refusal_quoted: refusal ? "'" + refusal.replace("'", "'\"'\"'") + "'" : '',
        declared      : chemistry,
        forced        : forced,
        generic       : chemistry in ['10x_3p', '10x_5p'] ? chemistry : '',
        // the valid-barcode floor applies to a forced chemistry only
        floor         : forced ? state.floor.toString() : '',
        create_bam    : bam_text == 'true',
        config        : config,
        cli           : cli.join(' '),
        run_id        : run_id,
        // shell lines for the script; $PWD is expanded by the shell
        config_cmds   : config.collect { kv -> "echo '${kv[0]},${kv[1]}'" }.join('\n'),
        library_cmds  : libraries.collect { lib -> "echo \"${lib[0]},\$PWD/${lib[1]},${lib[2]}\"" }.join('\n'),
        link_lines    : links.join('\n'),
        fastq_dirs    : libraries.collect { lib -> lib[1] }.join(' '),
    ]
}
