#!/usr/bin/env python3
"""Derivation of the PATHWAY module-local test fixtures (task 05; see README.md here).

Standard library only, deterministic (no random numbers, gzip without timestamp, '\\n' endings).

    python3 make_fixtures.py GOLDEN_TABLES_DIR [OUT_DIR]

GOLDEN_TABLES_DIR is magic-testdata/rnaseq/de/golden/SRP254919.deseq2/tables; OUT_DIR defaults to
the directory of this script. Besides writing the files, the script prints the hand-computed
values that tests 5, 6 and 16 assert (they are copied into README.md).
"""
import gzip
import math
import os
import sys

GOLDEN_PREFIX = "SRP254919"
DE_COLUMNS = ["gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
              "log2FoldChange_shrunk"]
GS_COLUMNS = ["db_key", "collection", "subcollection", "gs_name", "ensembl_gene", "gene_symbol"]
ALPHA_BAND_A = 0.6          # --alpha of test 16
ALPHA_BAND_LFC = 1.0        # --lfc_threshold of test 16 (given explicitly; the default was 1 when the fixture was made)


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    header = lines[0].split("\t")
    return header, [dict(zip(header, line.split("\t"))) for line in lines[1:] if line]


def num(text):
    return None if text == "NA" else float(text)


def write_text(path, text):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def write_gz(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            gz.write(text.encode("utf-8"))


def gmt(sets):
    return "".join(name + "\t" + desc + "\t" + "\t".join(members) + "\n" for name, desc, members in sets)


def fmt(x):
    return "NA" if x is None else repr(float(x))


def bh(pvalues):
    """Benjamini-Hochberg over the non-None values, as R's p.adjust(method = 'BH')."""
    idx = [i for i, p in enumerate(pvalues) if p is not None]
    n = len(idx)
    order = sorted(idx, key=lambda i: pvalues[i], reverse=True)
    out = [None] * len(pvalues)
    running = 1.0
    for rank_from_top, i in enumerate(order):
        rank = n - rank_from_top
        running = min(running, pvalues[i] * n / rank)
        out[i] = min(running, 1.0)
    return out


def main():
    golden_dir = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))
    report = []

    # ---------------------------------------------------------------- golden mouse table
    _, golden = read_tsv(os.path.join(golden_dir, GOLDEN_PREFIX + ".hND6_vs_mCherry.deseq2.results.tsv"))
    all_ids = set()
    for cid in ("hND6_vs_mCherry", "hND6_vs_mCherry_unadjusted", "batch_effect"):
        _, rows = read_tsv(os.path.join(golden_dir, "%s.%s.deseq2.results.tsv" % (GOLDEN_PREFIX, cid)))
        all_ids |= {r["gene_id"] for r in rows}
    by_stat = sorted(golden, key=lambda r: (-num(r["stat"]), r["gene_id"]))
    by_id = sorted(golden, key=lambda r: r["gene_id"])
    top_up = by_stat[:30]
    top_down = by_stat[-30:][::-1]
    spread = by_id[19::20]
    tiny = by_id[:3]
    up_degs = [r for r in by_stat if num(r["padj"]) is not None and num(r["padj"]) < 0.05 and num(r["log2FoldChange"]) > 0]
    pad = [r for r in by_stat if r not in up_degs][:1]       # the next gene by stat, to reach min_size 5
    custom = [
        ("CUSTOM_TOP_UP", "30 largest stat, hND6_vs_mCherry", top_up),
        ("CUSTOM_TOP_DOWN", "30 smallest stat, hND6_vs_mCherry", top_down),
        ("CUSTOM_SPREAD", "every 20th gene in gene_id order", spread),
        ("CUSTOM_TINY", "3 genes, below min_size", tiny),
        ("CUSTOM_UP_DEGS", "the up DEGs at padj < 0.05 plus one padding gene", up_degs + pad),
    ]
    write_text(os.path.join(out, "custom_mouse.gmt"), gmt([(n, d, [r["gene_name"] for r in m]) for n, d, m in custom]))
    ens_sets = []
    for n, d, members in custom:
        ids = [r["gene_id"] + (".%d" % (k % 9 + 1) if k % 3 == 0 else "") for k, r in enumerate(members)]
        ens_sets.append((n, d, ids))
    write_text(os.path.join(out, "custom_mouse_ensembl.gmt"), gmt(ens_sets))
    union = {r["gene_id"] for _, _, m in custom for r in m}
    report.append("custom_mouse: sets %s" % ", ".join("%s=%d" % (n, len(m)) for n, _, m in custom))
    report.append("custom_mouse: CUSTOM_UP_DEGS = %s (padding: %s)" % (", ".join(r["gene_name"] for r in up_degs), pad[0]["gene_name"]))
    report.append("custom_mouse_ensembl: distinct golden gene_ids %d, mapped %d, mapped_fraction %s"
                  % (len(all_ids), len(union & all_ids), repr(len(union & all_ids) / len(all_ids))))

    # ---------------------------------------------------------------- nomatch.gmt
    members = ["NOMATCH_%04d" % i for i in range(1, 31)]
    write_text(os.path.join(out, "nomatch.gmt"),
               gmt([("NOMATCH_SET_1", "no gene matches", members[:15]), ("NOMATCH_SET_2", "no gene matches", members[15:])]))

    # ---------------------------------------------------------------- all_na table
    rows = [DE_COLUMNS]
    for r in by_id[:50]:
        rows.append([r["gene_id"], r["gene_name"], r["baseMean"]] + ["NA"] * 6)
    write_text(os.path.join(out, GOLDEN_PREFIX + ".all_na.deseq2.results.tsv"), "".join("\t".join(x) + "\n" for x in rows))

    # ---------------------------------------------------------------- alpha_band.gmt
    band = [r for r in by_id if num(r["padj"]) is not None and 0.05 <= num(r["padj"]) < ALPHA_BAND_A
            and abs(num(r["log2FoldChange"])) >= ALPHA_BAND_LFC]
    write_text(os.path.join(out, "alpha_band.gmt"),
               gmt([("ALPHA_BAND", "hND6_vs_mCherry genes with 0.05 <= padj < %s and |log2FC| >= %s" % (ALPHA_BAND_A, ALPHA_BAND_LFC),
                     [r["gene_id"] for r in band])]))
    report.append("alpha_band: A = %s, lfc %s, size %d: %s" % (ALPHA_BAND_A, ALPHA_BAND_LFC, len(band),
                                                               ", ".join("%s (%s)" % (r["gene_name"], r["padj"]) for r in band)))

    # ---------------------------------------------------------------- mini_db and the id_rules table
    def ens(i):
        return "ENSG9%010d" % i

    def sym(i):
        return "TOYGENE%d" % i

    sets = {
        "toy_a": [("TOY_A_TOP", list(range(1, 13)) + [61, 62]),
                  ("TOY_A_BOTTOM", list(range(49, 61))),
                  ("TOY_A_MIDDLE", list(range(22, 41, 2)))],
        "toy_b": [("TOY_B_UPPER", list(range(1, 20, 2))),
                  ("TOY_B_LOWER", list(range(42, 61, 2))),
                  ("TOY_B_MIDDLE", list(range(13, 49))),
                  ("TOY_B_SMALL", [33, 34, 35])],
    }
    gs_rows = []
    for key in ("toy_a", "toy_b"):
        for name, genes in sets[key]:
            for g in genes:
                gs_rows.append([key, "TOY", key.upper(), name, ens(g), sym(g)])
    gs_rows.sort()
    write_gz(os.path.join(out, "mini_db", "genesets.tsv.gz"), "".join("\t".join(x) + "\n" for x in [GS_COLUMNS] + gs_rows))
    bad = [["toy.a" if x[0] == "toy_a" else x[0]] + x[1:] for x in gs_rows]
    write_gz(os.path.join(out, "bad_key_db", "genesets.tsv.gz"), "".join("\t".join(x) + "\n" for x in [GS_COLUMNS] + bad))

    stat_of = {i: 9.0 - (i - 1) * 18.0 / 59.0 for i in range(1, 61)}
    de = []   # (gene_id, gene_name, stat, padj_forced_na, role)
    for i in range(1, 61):
        if i == 5:
            de.append(("%s.1" % ens(5), "TOYGENE5_LOW", 2.0, False, "duplicate id, smaller |stat|"))
            de.append(("%s.2" % ens(5), sym(5), stat_of[5], False, "duplicate id, larger |stat| (survives)"))
            continue
        if i == 7:
            de.append(("%s.3" % ens(7), "TOYGENE7_ENS", 3.0, False, "Ensembl-mapped, smaller |stat|"))
            de.append(("TOYG00000000777", sym(7), stat_of[7], False, "symbol-mapped, same gene, larger |stat| (survives)"))
            continue
        gid = ens(i) if i % 5 == 0 else "%s.%d" % (ens(i), i % 7 + 1)
        de.append((gid, sym(i), stat_of[i], i in (28, 29, 30, 31), "regular"))
    de.append(("TOYG00000000061", sym(61), 5.5, False, "unknown id, known symbol (symbol fallback)"))
    de.append(("TOYG00000000062", "toygene62", 7.2, False, "case variant of TOYGENE62 (unmapped)"))
    de.append(("TOYG00000000901", "NOTINDB1", 0.5, False, "matches nothing"))
    de.append(("TOYG00000000902", "NOTINDB2", -0.4, False, "matches nothing"))

    lfc_se = 0.35
    pvals = [None if forced else math.erfc(abs(s) / math.sqrt(2.0)) for _, _, s, forced, _ in de]
    pvals_all = [math.erfc(abs(s) / math.sqrt(2.0)) for _, _, s, _, _ in de]
    padj = bh(pvals)
    table = []
    for k, (gid, name, s, forced, _) in enumerate(de):
        lfc = s * lfc_se
        table.append({"gene_id": gid, "gene_name": name, "baseMean": 100.0 + k, "log2FoldChange": lfc, "lfcSE": lfc_se,
                      "stat": s, "pvalue": pvals_all[k], "padj": padj[k], "log2FoldChange_shrunk": lfc * 0.8})
    table.sort(key=lambda r: (r["padj"] is None, r["padj"] if r["padj"] is not None else 0.0, r["gene_id"]))
    lines = ["\t".join(DE_COLUMNS)]
    for r in table:
        lines.append("\t".join(r[c] if isinstance(r[c], str) else fmt(r[c]) for c in DE_COLUMNS))
    write_text(os.path.join(out, "PRJ042.id_rules.deseq2.results.tsv"), "\n".join(lines) + "\n")

    # hand-computed values of test 6, by the rules of the brief (work item 5), independent of the module
    table_ens = {ens(g) for key in sets for _, genes in sets[key] for g in genes}
    table_sym = {sym(g) for key in sets for _, genes in sets[key] for g in genes}
    strip = lambda x: x.split(".")[0] if x.startswith("ENSG") else x
    mapped, key_of = 0, {}
    for r in table:
        sid = strip(r["gene_id"])
        if sid in table_ens:
            key = sid
        elif r["gene_name"] in table_sym:
            key = ens(int(r["gene_name"][7:]))
        else:
            key = None
        if key is not None:
            mapped += 1
            best = key_of.get(key)
            if best is None or abs(r["stat"]) > abs(best["stat"]) or (abs(r["stat"]) == abs(best["stat"]) and r["gene_id"] < best["gene_id"]):
                key_of[key] = r
    toy_a_union = {ens(g) for _, genes in sets["toy_a"] for g in genes}
    universe_a = sorted(k for k, r in key_of.items() if r["padj"] is not None and k in toy_a_union)
    up = sum(1 for r in key_of.values() if r["padj"] is not None and r["padj"] < 0.05 and r["log2FoldChange"] >= 1)
    down = sum(1 for r in key_of.values() if r["padj"] is not None and r["padj"] < 0.05 and r["log2FoldChange"] <= -1)
    report.append("id_rules: rows %d, distinct gene_id %d, mapped %d, mapped_fraction %s" % (len(table), len({r['gene_id'] for r in table}), mapped, repr(mapped / len(table))))
    report.append("id_rules: kept genes %d; survivors: gene 5 -> %s, gene 7 -> %s" % (len(key_of), key_of[ens(5)]["gene_name"], key_of[ens(7)]["gene_name"]))
    report.append("id_rules: toy_a ORA n_universe %d; up DEGs %d, down DEGs %d (kept genes)" % (len(universe_a), up, down))
    print("\n".join(report))


if __name__ == "__main__":
    main()
