#!/usr/bin/env python3
"""Write the module-local QUARTO_REPORT test fixtures (all synthetic; see README.md).

Usage: python make_fixtures.py MAGIC_TESTDATA_BASE

Copies tables and figures from the shared bundles_synthetic/ok/ set of the magic-testdata
checkout given as the argument and writes the bundles and the custom template below this
script's directory. Deterministic. Standard library only.
"""

import copy
import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOSTILE = "<script>alert(1)</script>"
MARKDOWN = "**bold** _emphasis_ `code` # not-a-heading [link](#x)"


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def tsv(rows):
    return "".join("\t".join(str(x) for x in row) + "\n" for row in rows)


def manifest(module, status="ok", reason=None, params=None, artifacts=None, metrics=None, warnings=None, analysis_id="PRJ042"):
    return {
        "schema_version": "1.0",
        "module": module,
        "analysis_id": analysis_id,
        "status": status,
        "status_reason": reason,
        "params": params if params is not None else {},
        "artifacts": artifacts if artifacts is not None else [],
        "metrics": metrics if metrics is not None else {},
        "warnings": warnings if warnings is not None else [],
    }


def artifact(aid, typ, fmt, path, section, kind, title, caption, contrast_id=None):
    return {"id": aid, "type": typ, "format": fmt, "path": path, "section": section, "kind": kind,
            "contrast_id": contrast_id, "title": title, "caption": caption}


def main():
    ok = Path(sys.argv[1]) / "rnaseq" / "de" / "fixtures" / "bundles_synthetic" / "ok"
    ok_deseq2 = json.loads((ok / "PRJ042.deseq2" / "manifest.json").read_text(encoding="utf-8"))
    ok_gsva = json.loads((ok / "PRJ042.gsva" / "manifest.json").read_text(encoding="utf-8"))

    for sub in ("bundles", "templates"):
        shutil.rmtree(HERE / sub, ignore_errors=True)

    # -- every boxed warning code -----------------------------------------------------------------
    root = HERE / "bundles" / "every_code" / "PRJ042.deseq2"
    (root / "tables").mkdir(parents=True)
    keep = {"deseq2.de_table.treatedA_vs_control", "deseq2.normalized_counts", "deseq2.vst",
            "deseq2.size_factors"}
    arts = []
    for a in ok_deseq2["artifacts"]:
        if a["id"] in keep:
            shutil.copyfile(ok / "PRJ042.deseq2" / a["path"], root / a["path"])
            arts.append(copy.deepcopy(a))
    meta_rows = [["sample", "condition", "batch"]] + [
        ["PRJ042_S01", "control", "b1"], ["PRJ042_S02", "control", "b2"], ["PRJ042_S03", "treatedA", "b1"],
        ["PRJ042_S04", "treatedA", "b2"], ["PRJ042_S05", "treatedB", "b1"], ["PRJ042_S06", "treatedB", "b2"]]
    write_text(root / "tables" / "PRJ042.sample_metadata.tsv", tsv(meta_rows))
    write_text(root / "tables" / "PRJ042.samples_removed.tsv", tsv([["sample"], ["PRJ042_S07"], ["PRJ042_S08"], ["bad id;x"]]))
    write_text(root / "tables" / "PRJ042.contrasts.resolved.tsv", tsv([
        ["contrast_id", "variable", "reference", "target", "formula", "comparison", "resolved_formula", "resolved_as", "shrinkage_used", "note"],
        ["treatedA_vs_control", "condition", "control", "treatedA", "NA", "NA", "~condition", "contrast", "ashr", "apeglm requested; ashr used"],
        ["treatedB_vs_control", "condition", "control", "treatedB", "NA", "NA", "~condition", "skipped", "NA", "skipped: treatedB has 1 sample; min_replicates 2"],
        ["batch_effect", "batch", "b1", "b2", "~ batch + condition", "NA", "~batch + condition", "skipped", "NA", "skipped: design not fittable after removal"]]))
    write_text(root / "tables" / "PRJ042.de_summary.tsv", tsv([
        ["contrast_id", "n_tested", "n_up", "n_down", "alpha", "lfc_threshold"],
        ["treatedA_vs_control", 30, 4, 3, 0.05, 1]]))
    arts += [
        artifact("deseq2.sample_metadata", "table", "tsv", "tables/PRJ042.sample_metadata.tsv", "eda", "sample_metadata",
                 "Sample metadata", "Metadata rows used, in matrix column order."),
        artifact("deseq2.samples_removed", "table", "tsv", "tables/PRJ042.samples_removed.tsv", "eda", "samples_removed",
                 "Samples removed", "Metadata samples without a matrix column."),
        artifact("deseq2.contrasts_resolved", "table", "tsv", "tables/PRJ042.contrasts.resolved.tsv", "multi_contrast",
                 "contrasts_resolved", "Resolved contrasts", "One row per input contrast row, in input order."),
        artifact("deseq2.de_summary", "table", "tsv", "tables/PRJ042.de_summary.tsv", "multi_contrast", "de_summary",
                 "DE summary", "Tested contrasts only."),
    ]
    tested = [c for c in ok_deseq2["metrics"]["contrasts"] if c["contrast_id"] == "treatedA_vs_control"]
    params = dict(ok_deseq2["params"], shrink="apeglm", batch_col=None, allow_missing_samples=True, sf_type="ratio")
    write_json(root / "manifest.json", manifest("deseq2", params=params, artifacts=arts, metrics={
        "n_samples": 6, "n_genes": 30, "sf_type_used": "poscounts", "contrasts": tested,
        "replicate_correlation": [{"group": "control", "n": 2, "min_spearman": 0.97},
                                  {"group": "treatedA", "n": 2, "min_spearman": 0.93},
                                  {"group": "treatedB", "n": 1, "min_spearman": None}]},
        warnings=["samples_missing_from_matrix:3", "design_unfittable_after_drop",
                  "low_replication:treatedA_vs_control", "contrast_skipped_low_replicates:treatedB_vs_control",
                  "contrast_skipped_unfittable_design:batch_effect", "size_factors_poscounts_fallback", "dispersion_fit_fallback",
                  "vst_small_matrix_fallback", "vst_log2_fallback", "apeglm_fallback_ashr:treatedA_vs_control"]))

    # -- pathway skipped for lack of reference data ------------------------------------------------
    write_json(HERE / "bundles" / "pathway_no_reference" / "PRJ042.pathway" / "manifest.json",
               manifest("pathway", status="skipped", reason="no_reference_data",
                        params={"species": "other", "dbs": None, "geneset_source": "none"},
                        metrics={"mapped_fraction": None, "contrasts": []}))

    # -- hostile strings, long and wide tables, unknown kinds --------------------------------------
    root = HERE / "bundles" / "hostile" / "PRJ042.gsva"
    (root / "tables").mkdir(parents=True)
    (root / "plots").mkdir(parents=True)
    for name in ("PRJ042.hallmark.gsva_heatmap.png", "PRJ042.hallmark.gsva_heatmap.pdf"):
        shutil.copyfile(ok / "PRJ042.gsva" / "plots" / name, root / "plots" / name)
    scores = (ok / "PRJ042.gsva" / "tables" / "PRJ042.hallmark.gsva_scores.tsv").read_text(encoding="utf-8").splitlines()
    scores.insert(2, "\t".join([HOSTILE] + ["0.1"] * 6))
    scores.insert(3, "\t".join([MARKDOWN] + ["-0.1"] * 6))
    write_text(root / "tables" / "PRJ042.hallmark.gsva_scores.tsv", "\n".join(scores) + "\n")
    long_rows = [["set_id", "score"]] + [["SET_%04d" % i, "%.3f" % (i / 1005.0)] for i in range(1, 1006)]
    write_text(root / "tables" / "PRJ042.long.tsv", tsv(long_rows))
    wide_rows = [["gs_name"] + ["PRJ042_S%02d" % i for i in range(1, 31)],
                 ["SET_WIDE_1"] + ["%.2f" % (i / 10.0) for i in range(1, 31)]]
    write_text(root / "tables" / "PRJ042.wide.tsv", tsv(wide_rows))
    write_text(root / "tables" / "PRJ042.extra.json", '{"note": "a data artifact that is listed, not embedded"}\n')
    arts = [
        artifact("gsva.gsva_table.hallmark", "table", "tsv", "tables/PRJ042.hallmark.gsva_scores.tsv", "gsva", "gsva_table",
                 "GSVA scores " + HOSTILE + " " + MARKDOWN, "Caption with " + HOSTILE + " and " + MARKDOWN),
        artifact("gsva.gsva_heatmap.hallmark.png", "plot", "png", "plots/PRJ042.hallmark.gsva_heatmap.png", "gsva",
                 "gsva_heatmap", "Heatmap " + HOSTILE, "Figure caption " + MARKDOWN),
        artifact("gsva.gsva_heatmap.hallmark.pdf", "plot", "pdf", "plots/PRJ042.hallmark.gsva_heatmap.pdf", "gsva",
                 "gsva_heatmap", "Heatmap " + HOSTILE, "Figure caption " + MARKDOWN),
        artifact("gsva.long_table", "table", "tsv", "tables/PRJ042.long.tsv", "gsva", "long_table",
                 "Long table", "1005 data rows; the report embeds the first 1000."),
        artifact("gsva.wide_table", "table", "tsv", "tables/PRJ042.wide.tsv", "gsva", "wide_table",
                 "Wide table", "31 columns; the report lists it without embedding."),
        artifact("gsva.extra_data", "data", "json", "tables/PRJ042.extra.json", "gsva", "extra_data",
                 "Extra data", "A json data artifact; listed, not embedded."),
    ]
    write_json(root / "manifest.json", manifest("gsva", params=dict(ok_gsva["params"], note=HOSTILE),
                                                artifacts=arts, metrics=ok_gsva["metrics"],
                                                warnings=["note:" + HOSTILE + " " + MARKDOWN]))

    # -- broken bundles (each invalid by design) ---------------------------------------------------
    write_text(HERE / "bundles" / "broken_json" / "PRJ042.deseq2" / "manifest.json", '{"schema_version": "1.0", "module": \n')
    vst = (ok / "PRJ042.deseq2" / "tables" / "PRJ042.vst.tsv").read_text(encoding="utf-8")
    for name, path in (("missing_artifact", "tables/PRJ042.missing.tsv"), ("dotdot_path", "tables/../tables/PRJ042.vst.tsv")):
        root = HERE / "bundles" / name / "PRJ042.deseq2"
        write_text(root / "tables" / "PRJ042.vst.tsv", vst)
        write_json(root / "manifest.json", manifest("deseq2", artifacts=[
            artifact("deseq2.vst", "table", "tsv", path, "eda", "vst", "Variance-stabilised expression", "")],
            metrics={"n_samples": 6, "n_genes": 30, "contrasts": []}))
    write_json(HERE / "bundles" / "no_samples_removed" / "PRJ042.deseq2" / "manifest.json",
               manifest("deseq2", metrics={"n_samples": 6, "n_genes": 30, "contrasts": []},
                        warnings=["samples_missing_from_matrix:1"]))
    write_json(HERE / "bundles" / "other_analysis" / "PRJ043.de_plots" / "manifest.json",
               manifest("de_plots", analysis_id="PRJ043", metrics={"n_samples": 6, "n_genes": 30}))

    # -- a caller's own template, named report.qmd -------------------------------------------------
    write_text(HERE / "templates" / "report.qmd", "\n".join([
        "---",
        'title: "`r params$title`"',
        "engine: knitr",
        "format: html",
        "params:",
        '  title: "Custom"',
        '  subtitle: ""',
        '  bundles_dir: "bundles"',
        "---",
        "",
        "MAGICCUSTOMSENTINEL: this caller template rendered.",
        "",
        "```{r}",
        "#| echo: false",
        'cat("Bundles found:", length(list.files(params$bundles_dir)), "\\n")',
        "```",
        ""]))


if __name__ == "__main__":
    main()
