#!/usr/bin/env bash
# One capture through `cellranger count`: FASTQ links under the names Cell Ranger expects,
# the config CSV written from the declared inputs, an early check of the detected chemistry
# against a declared generic one, the vendor's own error on failure, and the outputs renamed
# after the capture.
set -euo pipefail
export TENX_DISABLE_TELEMETRY=1

capture='${meta.id}'
run_id='${prep.run_id}'
declared='${prep.declared}'
forced='${prep.forced ?: ''}'
generic='${prep.generic}'
floor='${prep.floor}'

refusal=${prep.refusal ? prep.refusal_quoted : "''"}
if [ -n "\$refusal" ]; then
    echo "\$refusal" >&2
    exit 64
fi

# Helper run by the Python that ships inside Cell Ranger (h5py is part of it): chemistry
# definitions, the chemistry detector's output, the matrix attributes and the metrics.
cr_home=\$(dirname "\$(dirname "\$(readlink -f "\$(command -v cellranger)")")")
cr_python="\$cr_home/external/anaconda/bin/python3"
cat > .magic_cellranger.py <<'END_PY'
import csv
import json
import sys


def end_of(description):
    d = description or ''
    if d.startswith("Single Cell 3'"):
        return '10x_3p'
    if d.startswith("Single Cell 5'"):
        return '10x_5p'
    if 'Flex' in d or 'Fixed RNA' in d:
        return '10x_flex'
    return 'unknown'


def text(value):
    if isinstance(value, bytes):
        return value.decode('utf-8')
    return None if value is None else str(value)


def snake(name):
    s = ''.join(ch if ch.isalnum() else '_' for ch in name.lower())
    while '__' in s:
        s = s.replace('__', '_')
    return s.strip('_')


def number(value):
    t = value.strip().replace(',', '')
    scale = 1.0
    if t.endswith('%'):
        t, scale = t[:-1], 0.01
    try:
        n = int(t)
        return n if scale == 1.0 else n * scale
    except ValueError:
        pass
    try:
        return float(t) * scale
    except ValueError:
        return value


def chemdef(defs_path, name):
    defs = json.load(open(defs_path))
    entry = defs.get(name)
    if not entry or entry.get('name') != name:
        sys.exit(1)
    print(entry.get('description', ''))


def detect(outs_path):
    outs = json.load(open(outs_path))
    defs = outs.get('chemistry_defs') or {}
    chem = defs.get('Gene Expression')
    if chem is None and len(defs) == 1:
        chem = list(defs.values())[0]
    description = (chem or {}).get('description', '')
    print(end_of(description) + '|' + description)


def metrics(capture, declared, forced, floor, raw_h5, summary_csv, out_path):
    import h5py
    with h5py.File(raw_h5, 'r') as h5:
        description = text(h5.attrs.get('chemistry_description')) or ''
        version = text(h5.attrs.get('software_version'))
    alignment, groups, cells = {}, set(), {}
    with open(summary_csv, newline='') as fh:
        for row in csv.DictReader(fh):
            if row.get('Library Type') != 'Gene Expression':
                continue
            key, value = snake(row['Metric Name']), number(row['Metric Value'])
            if row.get('Category') == 'Cells' and not row.get('Grouped By'):
                cells[key] = value
            elif row.get('Category') == 'Library' and row.get('Grouped By') == 'Physical library ID':
                groups.add(row['Group Name'])
                alignment.setdefault(row['Group Name'], {})[key] = value
    if len(groups) == 1:
        valid = alignment[list(groups)[0]].get('valid_barcodes')
        alignment = alignment[groups.pop()]
    else:
        fractions = [g.get('valid_barcodes') for g in alignment.values() if g.get('valid_barcodes') is not None]
        valid = min(fractions) if fractions else None
    result = {
        'capture_id': capture,
        'source': 'cellranger',
        'cellranger_version': version,
        'chemistry_declared': declared,
        'chemistry_forced': forced or None,
        'chemistry_detected': end_of(description),
        'chemistry_description': description,
        'min_valid_barcodes': float(floor) if floor else None,
        'alignment': alignment,
        'cell_calling': cells,
    }
    with open(out_path, 'w') as fh:
        json.dump(result, fh, indent=2)
        fh.write(chr(10))
    print(end_of(description) + '|' + description + '|' + ('NA' if valid is None else repr(valid)))


if __name__ == '__main__':
    command, arguments = sys.argv[1], sys.argv[2:]
    {'chemdef': chemdef, 'detect': detect, 'metrics': metrics}[command](*arguments)
END_PY
magic_py() {
    "\$cr_python" -I .magic_cellranger.py "\$@"
}

contradiction() {
    # \$1: end|description of the detected chemistry
    local end="\${1%%|*}" description="\${1#*|}"
    echo "Capture \$capture: the input table declares chemistry \$declared, but Cell Ranger detected \$description (\$end)." >&2
}

# A versioned chemistry is forced under the vendor's name for it; the name must be defined
# in this image's chemistry definitions.
if [ -n "\$forced" ]; then
    if ! magic_py chemdef "\$cr_home/lib/python/cellranger/chemistry_defs.json" "\$forced" > /dev/null; then
        echo "Capture \$capture: chemistry \$declared maps to the Cell Ranger chemistry \$forced, which this Cell Ranger image does not define." >&2
        exit 64
    fi
fi

# FASTQ files are linked, never copied, under the Illumina names Cell Ranger expects.
mkdir -p ${prep.fastq_dirs}
${prep.link_lines}

{
    echo '[gene-expression]'
    echo "reference,\$PWD/${reference}"
    echo 'create-bam,${prep.create_bam}'
    echo 'skip-cell-annotation,true'
    if [ -n "\$forced" ]; then echo "chemistry,\$forced"; fi
    ${prep.config_cmds}
    echo ''
    echo '[libraries]'
    echo 'fastq_id,fastqs,feature_types'
    ${prep.library_cmds}
} > config.csv
cat config.csv

# Cell Ranger runs in its own process group, so that the whole pipestance can be stopped.
# --disable-ui is fixed: Cell Ranger serves a web interface on a TCP port by default, and a
# task must never open a port on a compute node.
detector="\$run_id/SC_MULTI_CS/SC_MULTI_CORE/MULTI_CHEMISTRY_DETECTOR/DETECT_COUNT_CHEMISTRY/fork0"
setsid cellranger count --id "\$run_id" --config config.csv --localcores ${task.cpus} ${prep.localmem} --disable-ui ${prep.cli} 2>&1 &
cr_pid=\$!

# A declared generic chemistry is compared with the detection as soon as the detector
# stage has finished, before the long stages run.
checked=''
if [ -n "\$generic" ]; then
    while kill -0 "\$cr_pid" 2>/dev/null; do
        if [ -z "\$checked" ] && [ -f "\$detector/_complete" ] && [ -f "\$detector/_outs" ]; then
            checked=\$(magic_py detect "\$detector/_outs" || true)
            if [ -n "\$checked" ] && [ "\${checked%%|*}" != "\$generic" ]; then
                kill -TERM -- "-\$cr_pid" 2>/dev/null || true
                wait "\$cr_pid" || true
                echo "Capture \$capture: Cell Ranger was stopped after its chemistry detection."
                contradiction "\$checked"
                exit 65
            fi
            echo "Chemistry detection: \${checked#*|} (declared \$declared)"
            break
        fi
        sleep 5
    done
fi
status=0
wait "\$cr_pid" || status=\$?

if [ "\$status" -ne 0 ]; then
    # the error file that matters is named in _log (a failure leaves several _errors files)
    echo "Capture \$capture: cellranger count failed with exit status \$status." >&2
    errors=''
    if [ -f "\$run_id/_log" ]; then
        errors=\$(awk 'found {print; exit} /Pipestance failed. Error log at:/ {found = 1}' "\$run_id/_log")
    fi
    if [ -n "\$errors" ] && [ -f "\$errors" ]; then
        echo "The end of its error log (\$errors):" >&2
        tail -n 40 "\$errors" >&2
    elif [ -f "\$run_id/_log" ]; then
        echo "The end of its log:" >&2
        tail -n 40 "\$run_id/_log" >&2
    fi
    exit "\$status"
fi

outs="\$run_id/outs"
sample_outs="\$outs/per_sample_outs/\$run_id"
mv "\$outs/raw_feature_bc_matrix.h5" ${prefix}.raw_feature_bc_matrix.h5
mv "\$outs/filtered_feature_bc_matrix.h5" ${prefix}.filtered_feature_bc_matrix.h5
mv "\$sample_outs/metrics_summary.csv" ${prefix}.metrics_summary.csv
mv "\$sample_outs/web_summary.html" ${prefix}.web_summary.html
if [ -f "\$sample_outs/sample_alignments.bam" ]; then
    mv "\$sample_outs/sample_alignments.bam" ${prefix}.bam
    for index in bai csi; do
        if [ -f "\$sample_outs/sample_alignments.bam.\$index" ]; then
            mv "\$sample_outs/sample_alignments.bam.\$index" ${prefix}.bam.\$index
        fi
    done
fi

detected=\$(magic_py metrics "\$capture" "\$declared" "\$forced" "\$floor" ${prefix}.raw_feature_bc_matrix.h5 ${prefix}.metrics_summary.csv ${prefix}.metrics.json)
valid=\${detected##*|}
detected=\${detected%|*}
echo "Detected chemistry: \${detected#*|}; valid barcodes: \$valid"
if [ -n "\$generic" ] && [ "\${detected%%|*}" != "\$generic" ]; then
    contradiction "\$detected"
    exit 65
fi
# A forced chemistry is not checked by Cell Ranger: a wrong one runs to the end with few valid
# barcodes. The task fails when the fraction is below the floor (0 turns the check off).
if [ -n "\$forced" ] && [ "\$valid" != NA ] && awk -v v="\$valid" -v f="\$floor" 'BEGIN { exit !(v < f) }'; then
    echo "Capture \$capture: under the declared chemistry \$declared, forced as \$forced, Cell Ranger found a valid-barcode fraction of \$valid, below the floor of \$floor (--min-valid-barcodes)." >&2
    exit 65
fi

cat <<-END_VERSIONS > versions.yml
"${task.process}":
    cellranger: \$(cellranger --version | sed 's/^cellranger //')
END_VERSIONS
