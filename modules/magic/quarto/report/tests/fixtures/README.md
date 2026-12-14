# QUARTO_REPORT module-local test fixtures

**Everything here is synthetic.** These files cover test cases of
`modules/magic/quarto/report/tests/main.nf.test` that the shared fixtures in
`magic-testdata/rnaseq/de/fixtures/bundles_synthetic/` do not hold. Analysis `PRJ042` (one
bundle `PRJ043`), samples `PRJ042_S01`..`S08`, contrasts `treatedA_vs_control`,
`treatedB_vs_control`, `batch_effect`.

## Derivation

Every file except this README and the script is written by `make_fixtures.py` (standard library
only, deterministic), which copies tables and figures from the shared `bundles_synthetic/ok/`
set of `magic-testdata`:

```bash
WS=/path/to/workspace
PY_IMG=community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41
F="$WS/magic-modules/modules/magic/quarto/report/tests/fixtures"
docker run --rm -u "$(id -u):$(id -g)" -v "$WS:$WS" -w "$F" "$PY_IMG" python make_fixtures.py "$WS/magic-testdata"
```

The script deletes and rewrites `bundles/` and `templates/`.

## Contents

| Path | Content | Test | Validator |
|---|---|---|---|
| `bundles/every_code/PRJ042.deseq2/` | `ok` bundle from `ok/PRJ042.deseq2` (its `treatedA_vs_control` table, normalized counts, VST, size factors) with contrast rows `treatedA_vs_control` (tested), `treatedB_vs_control` and `batch_effect` (skipped); `samples_removed.tsv` with `PRJ042_S07`, `PRJ042_S08` and `bad id;x` (C-locale order); `params.sf_type` `ratio` and `metrics.sf_type_used` `poscounts`; warnings in the `deseq2` warning order (see Warnings in `tests/README.md`): `samples_missing_from_matrix:3`, `design_unfittable_after_drop`, `low_replication:treatedA_vs_control`, `contrast_skipped_low_replicates:treatedB_vs_control`, `contrast_skipped_unfittable_design:batch_effect`, `size_factors_poscounts_fallback`, `dispersion_fit_fallback`, `vst_small_matrix_fallback`, `vst_log2_fallback`, `apeglm_fallback_ashr:treatedA_vs_control` | warning boxes, every code | valid |
| `bundles/pathway_no_reference/PRJ042.pathway/` | `skipped` / `no_reference_data`, no artifacts | skipped bundle | valid |
| `bundles/hostile/PRJ042.gsva/` | title, caption, warning, a `params` value and two table cells holding `<script>alert(1)</script>` and Markdown markup; the `ok/` GSVA heatmap PNG and PDF; a 1005-row table (`long_table`), a 31-column table (`wide_table`) and a `json` data artifact (`extra_data`), all with kinds the report does not know | hostile strings | valid |
| `bundles/broken_json/PRJ042.deseq2/` | a truncated `manifest.json` | broken bundle (a) | invalid by design |
| `bundles/missing_artifact/PRJ042.deseq2/` | an artifact whose path does not exist | broken bundle (b) | invalid by design |
| `bundles/dotdot_path/PRJ042.deseq2/` | an artifact path `tables/../tables/PRJ042.vst.tsv` (the file exists) | broken bundle (c) | invalid by design |
| `bundles/no_samples_removed/PRJ042.deseq2/` | warning `samples_missing_from_matrix:1` without a `deseq2.samples_removed` artifact | broken bundle (d) | passes the schema; by design, the warning comes without the artifact that lists the removed samples |
| `bundles/other_analysis/PRJ043.de_plots/` | an `ok` `de_plots` manifest of analysis `PRJ043`, no artifacts | mixed analyses | valid |
| `bundles/interactive/PRJ042.deseq2/`, `PRJ042.de_plots/` | samples `PRJ042_S01`..`S06` (control/treated, batch b1/b2); `de_plots` with PCA coordinate tables of both matrices (synthetic scores; variance 60, 25, 8, 4, 2, 1 %), the `ok/` PCA, sample-distance, volcano, heatmap and UpSet figures as copies, five contrasts (no Venn), a requested-genes table with the statuses `expressed`, `low_expression`, `not_in_annotation`; `deseq2` with sample metadata, resolved contrasts and DE summary only | every section with the shared `ok/` pathway, gsva, wgcna, string_ppi | valid |
| `bundles/contrasts4/PRJ042.de_plots/` | four contrasts with Venn and UpSet (figure copies) | Venn at four contrasts | valid |
| `bundles/contrasts7/PRJ042.de_plots/` | seven contrasts, UpSet only | dropdown above six contrasts | valid |
| `bundles/hostile_pca/PRJ042.deseq2/`, `PRJ042.de_plots/` | as `interactive`, two contrasts, with the sample name `<script>alert(3)</script>`, the group label `treated<img src=x onerror=alert(2)></script>&amp;"'` and the metadata column `batch<b>"x` | hostile strings in the interactive PCA | valid (the schema does not see table contents) |
| `templates/webfont.qmd` | a minimal template with Quarto's flatly theme, which imports a web font from a remote address | negative case of the self-containment check | - |
| `templates/report.qmd` | a minimal caller template, named `report.qmd`, declaring the three parameters and printing the sentinel `MAGICCUSTOMSENTINEL` | custom template | - |
