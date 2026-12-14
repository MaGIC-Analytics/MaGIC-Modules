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

    # -- interactive PCA, requested-gene statuses, navigation, the Venn/UpSet rule -----------------
    plots = ok / "PRJ042.de_plots" / "plots"
    samples = ["PRJ042_S%02d" % i for i in range(1, 7)]
    groups = ["control", "control", "control", "treated", "treated", "treated"]
    batches = ["b1", "b1", "b2", "b1", "b2", "b2"]

    def copy_figure(src_stem, root, rel_stem):
        for ext in ("png", "pdf"):
            (root / (rel_stem + "." + ext)).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(plots / (src_stem + "." + ext), root / (rel_stem + "." + ext))

    def figure(root, src_stem, rel_stem, aid, section, kind, title, caption, contrast_id=None):
        copy_figure(src_stem, root, rel_stem)
        return [artifact(aid + "." + ext, "plot", ext, rel_stem + "." + ext, section, kind, title, caption, contrast_id)
                for ext in ("png", "pdf")]

    def pca_tables(root, stem, sample_names, matrix_text):
        k = len(sample_names)
        rows = [["sample"] + ["PC%d" % (j + 1) for j in range(k)]]
        for i, name in enumerate(sample_names):
            # deterministic synthetic scores: groups apart on PC1, batches apart on PC2
            rows.append([name] + ["%.6f" % ((-3.0 if groups[i] == "control" else 3.0) + 0.1 * i if j == 0 else
                                            (1.5 if batches[i] == "b1" else -1.5) if j == 1 else 0.01 * (i - j)) for j in range(k)])
        percent = [60.0, 25.0, 8.0, 4.0, 2.0, 1.0][:k]
        write_text(root / ("PRJ042.%s.scores.tsv" % stem), tsv(rows))
        write_text(root / ("PRJ042.%s.variance.tsv" % stem), tsv([["component", "variance_percent"]] + [["PC%d" % (j + 1), p] for j, p in enumerate(percent)]))
        title = "PCA" if stem == "pca" else "PCA, batch-corrected"
        return [
            artifact("de_plots.%s_scores" % stem, "table", "tsv", "PRJ042.%s.scores.tsv" % stem, "eda", "%s_scores" % stem,
                     title + ": sample coordinates", "Coordinates of every sample on the first %d principal components of %s (the 500 most variable genes, centred, not scaled); the same computation as the PCA figure." % (k, matrix_text)),
            artifact("de_plots.%s_variance" % stem, "table", "tsv", "PRJ042.%s.variance.tsv" % stem, "eda", "%s_variance" % stem,
                     title + ": variance explained", "Percentage of the total variance of the 500 genes used that each principal component of %s explains." % matrix_text)]

    def de_plots_bundle(root, contrast_ids, venn, interactive, sample_names=samples):
        arts = figure(root, "PRJ042.pca", "PRJ042.pca", "de_plots.pca", "eda", "pca", "PCA",
                      "First two principal components of the VST matrix (the 500 most variable genes, centred, not scaled), coloured by condition.")
        if interactive:
            arts += figure(root, "PRJ042.pca", "PRJ042.pca_batch_corrected", "de_plots.pca_batch_corrected", "eda", "pca_batch_corrected",
                           "PCA, batch-corrected", "First two principal components of the batch-corrected VST matrix (the 500 most variable genes, centred, not scaled), coloured by condition. The batch-corrected matrix is for exploration only.")
            arts += pca_tables(root, "pca", sample_names, "the VST matrix") + pca_tables(root, "pca_batch_corrected", sample_names, "the batch-corrected VST matrix")
            arts += figure(root, "PRJ042.sample_distance", "PRJ042.sample_distance", "de_plots.sample_distance", "eda", "sample_distance",
                           "Sample distances", "Euclidean distances between samples on the VST matrix (all 30 genes), rows and columns clustered.")
            write_text(root / "PRJ042.requested_genes.tsv", tsv([
                ["requested", "gene_id", "gene_name", "status", "expression_status", "max_count"],
                ["GENE_A", "ENSG00000000001", "GENE_A", "found", "expressed", 812],
                ["GENE_B", "NA", "NA", "not_found", "low_expression", 6],
                ["GENE_C", "NA", "NA", "not_found", "not_in_annotation", "NA"]]))
            arts.append(artifact("de_plots.requested_genes", "table", "tsv", "PRJ042.requested_genes.tsv", "eda", "requested_genes",
                                 "Requested genes", "3 requested gene(s): 1 found in the VST matrix, 2 not found."))
        for cid in contrast_ids:
            arts += figure(root, "PRJ042.treatedA_vs_control.volcano", "%s/PRJ042.%s.volcano" % (cid, cid), "de_plots.volcano." + cid,
                           "contrast", "volcano", "Volcano plot", "Unshrunk log2 fold change against -log10 adjusted p-value for %s." % cid, cid)
            if interactive and cid == contrast_ids[0]:
                arts += figure(root, "PRJ042.treatedA_vs_control.top_deg_heatmap", "%s/PRJ042.%s.top_deg_heatmap" % (cid, cid),
                               "de_plots.top_deg_heatmap." + cid, "contrast", "top_deg_heatmap", "Top DEGs", "Top DEGs of %s." % cid, cid)
        if venn:
            arts += figure(root, "PRJ042.venn", "PRJ042.venn", "de_plots.venn", "multi_contrast", "venn", "DEG overlap (Venn)",
                           "Overlap of the DEG sets of the %d contrasts with at least one DEG." % len(contrast_ids))
        arts += figure(root, "PRJ042.upset", "PRJ042.upset", "de_plots.upset", "multi_contrast", "upset", "DEG overlap (UpSet)",
                       "Intersections of the DEG sets of the %d contrasts with at least one DEG." % len(contrast_ids))
        write_json(root / "manifest.json", manifest("de_plots", params={"alpha": 0.05, "lfc_threshold": 0, "top_n": 20, "color_by": "condition",
                                                                         "n_requested_genes": 3 if interactive else 0},
                                                    artifacts=arts, metrics={"n_samples": len(sample_names), "n_genes": 30}))

    def deseq2_bundle(root, contrast_ids, sample_names=samples, condition=groups, batch_name="batch"):
        write_text(root / "tables" / "PRJ042.sample_metadata.tsv",
                   tsv([["sample", "condition", batch_name]] + [[n, c, b] for n, c, b in zip(sample_names, condition, batches)]))
        write_text(root / "tables" / "PRJ042.contrasts.resolved.tsv", tsv(
            [["contrast_id", "variable", "reference", "target", "formula", "comparison", "resolved_formula", "resolved_as", "shrinkage_used", "note"]] +
            [[cid, "condition", "control", "treated", "NA", "NA", "~batch + condition", "contrast", "ashr", "NA"] for cid in contrast_ids]))
        write_text(root / "tables" / "PRJ042.de_summary.tsv", tsv([["contrast_id", "n_tested", "n_up", "n_down", "alpha", "lfc_threshold"]] +
                                                               [[cid, 30, 4, 3, 0.05, 0] for cid in contrast_ids]))
        write_json(root / "manifest.json", manifest("deseq2", params={
            "alpha": 0.05, "lfc_threshold": 0, "shrink": "ashr", "batch_col": "batch", "min_count": 10, "min_samples": 3,
            "min_replicates": 2, "allow_missing_samples": False, "input_type": "counts", "sf_type": "ratio"},
            artifacts=[
                artifact("deseq2.sample_metadata", "table", "tsv", "tables/PRJ042.sample_metadata.tsv", "eda", "sample_metadata",
                         "Sample metadata", "Metadata rows used, in matrix column order."),
                artifact("deseq2.contrasts_resolved", "table", "tsv", "tables/PRJ042.contrasts.resolved.tsv", "multi_contrast",
                         "contrasts_resolved", "Resolved contrasts", "One row per input contrast row, in input order."),
                artifact("deseq2.de_summary", "table", "tsv", "tables/PRJ042.de_summary.tsv", "multi_contrast", "de_summary",
                         "DE summary", "Tested contrasts only.")],
            metrics={"n_samples": len(sample_names), "n_genes": 30, "sf_type_used": "ratio",
                     "contrasts": [{"contrast_id": cid, "n_tested": 30, "n_up": 4, "n_down": 3, "alpha": 0.05, "lfc_threshold": 0} for cid in contrast_ids]}))

    five = ["treatedA_vs_control", "treatedB_vs_control", "treated_vs_control", "control_vs_treated", "batch_b2_vs_b1"]
    de_plots_bundle(HERE / "bundles" / "interactive" / "PRJ042.de_plots", five, venn=False, interactive=True)
    deseq2_bundle(HERE / "bundles" / "interactive" / "PRJ042.deseq2", five)
    de_plots_bundle(HERE / "bundles" / "contrasts4" / "PRJ042.de_plots", five[:4], venn=True, interactive=False)
    de_plots_bundle(HERE / "bundles" / "contrasts7" / "PRJ042.de_plots", five + ["contrast_6", "contrast_7"], venn=False, interactive=False)
    # hostile strings in the data the interactive PCA shows: a sample name (it is never an ID that
    # DE_PLOTS would accept, but the report must not trust the table), a group label and a column name
    hostile_samples = [HOSTILE.replace("alert(1)", "alert(3)")] + samples[1:]
    hostile_groups = ["control", "control", "control"] + ["treated<img src=x onerror=alert(2)></script>&amp;\"'"] * 3
    root = HERE / "bundles" / "hostile_pca"
    groups_saved = list(groups)
    groups[:] = hostile_groups
    de_plots_bundle(root / "PRJ042.de_plots", five[:2], venn=True, interactive=True, sample_names=hostile_samples)
    deseq2_bundle(root / "PRJ042.deseq2", five[:2], sample_names=hostile_samples, condition=hostile_groups, batch_name="batch<b>\"x")
    groups[:] = groups_saved

    # -- a template that imports a web font: the self-containment check must catch it --------------
    write_text(HERE / "templates" / "webfont.qmd", "\n".join([
        "---",
        'title: "`r params$title`"',
        "engine: knitr",
        "format:",
        "  html:",
        "    embed-resources: true",
        "    theme: flatly",
        "params:",
        '  title: "Web font"',
        '  subtitle: ""',
        '  bundles_dir: "bundles"',
        "---",
        "",
        "The flatly theme imports its web font from a remote address: a negative case for the self-containment check.",
        ""]))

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
