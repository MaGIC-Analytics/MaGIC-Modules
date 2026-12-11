#!/usr/bin/env python3
"""Write the DESEQ2 module-local fixture salmon_every_gene_zero/ (see README.md).

Usage: python3 make_fixtures.py SALMON_RESULTS_DIR

SALMON_RESULTS_DIR is the unpacked nf-core test-datasets archive
genomics/eukaryotes/saccharomyces_cerevisiae/salmon_results.tar.gz (the directory holding
RAP1_IAA_30M_REP1/ ... WT_REP2/). Standard library only, deterministic: the script deletes and
rewrites salmon_every_gene_zero/ beside itself.
"""
import pathlib
import shutil
import sys

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "salmon_every_gene_zero"

# source sample -> opaque fixture sample, in this order (the zeroing rule uses the position)
SAMPLES = [
    ("RAP1_IAA_30M_REP1", "PRJ042_S01"),
    ("RAP1_UNINDUCED_REP1", "PRJ042_S02"),
    ("RAP1_UNINDUCED_REP2", "PRJ042_S03"),
    ("WT_REP1", "PRJ042_S04"),
    ("WT_REP2", "PRJ042_S05"),
]
HEADER = "Name\tLength\tEffectiveLength\tTPM\tNumReads"


def read_quant(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0] != HEADER:
        sys.exit("unexpected header in %s" % path)
    return lines[1:]


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    src = pathlib.Path(sys.argv[1])
    tables = [read_quant(src / name / "quant.sf") for name, _ in SAMPLES]
    names = [[line.split("\t")[0] for line in t] for t in tables]
    if any(n != names[0] for n in names):
        sys.exit("the quant.sf files do not list the same transcripts in the same order")
    if OUT.exists():
        shutil.rmtree(OUT)
    for s, (_, fixture_id) in enumerate(SAMPLES):
        out_lines = [HEADER]
        for i, line in enumerate(tables[s]):
            fields = line.split("\t")
            # transcript i (0-based, quant.sf order) is zeroed in sample i mod 5: with the
            # identity tx2gene every gene then has a zero in at least one sample
            if i % len(SAMPLES) == s:
                fields[3] = "0.000000"
                fields[4] = "0.000"
            out_lines.append("\t".join(fields))
        target = OUT / fixture_id
        target.mkdir(parents=True)
        (target / "quant.sf").write_text("\n".join(out_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
