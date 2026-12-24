# QUARTO_STAGE module-local test fixtures

**Everything here is synthetic.** Analysis `PRJ042`. The bundles the notebooks read are the
skeleton bundles of `magic-testdata` (`scrna/skeleton/bundles/PRJ042.mock_py_gpu`,
`PRJ042.mock_r_anndata`), and the bundle groups are those of `magic-testdata`
(`scrnaseq/stage_groups/pseudobulk/`, `subsets/` and the invalid entries in `invalid/`); these
files cover what `magic-testdata` does not hold.

| File | Content |
|---|---|
| `01_mock_py.qmd` | Python stage notebook (Jupyter engine, kernel `magic-py-gpu-base`): reads `01_mock_py.params.yml` with PyYAML, finds the `.h5ad` checkpoint of bundle `mock_py_gpu` through its `manifest.json`, loads it with `anndata` and draws the embedding with Matplotlib. Prints `MAGIC-STAGE-CELLS <n>`, the Python type of every params value (`MAGIC-PARAM-TYPES key=type ...`) and whether each primary input exists (`MAGIC-PRIMARY ...`). One cell returns `adata.obs.head()`, an HTML table, for which Quarto records two CDN script tags in the freeze entry. Ends with an "Extend this analysis" section. |
| `02_mock_r.qmd` | R stage notebook (`engine: knitr`): reads `02_mock_r.params.yml` with R's `yaml`, the table of bundle `mock_r_anndata` and the `.h5ad` checkpoint of bundle `mock_py_gpu` (with `anndataR`, no Python) through their manifests, draws the table with `ggplot2`, and prints the same three marker lines with R classes. |
| `03_shared_py.qmd` | Python stage notebook (Jupyter engine) that reads its params file and the shared file `magic_test_settings.yml` from its own folder and prints `MAGIC-SHARED-LABEL <label>` and `MAGIC-SHARED-POINTS <n>`. Needs no bundle. |
| `04_widgets_r.qmd` | R stage notebook (`engine: knitr`, kernel `magic-r-enrich`) that reads the shared file `magic_test_settings.yml`, prints `MAGIC-SHARED-LABEL <label>`, and draws a plotly scatter and a DT table of synthetic values (seed 42). Rendered in an image with plotly and DT. Needs no bundle. |
| `05_groups_r.qmd` | R stage notebook (`engine: knitr`) that reads bundle groups: reads `05_groups_r.params.yml`, the table of bundle `mock_r_anndata` (`MAGIC-ORDINARY-ROWS <n>`), and every bundle of every group in `bundle_groups` through its manifest and table, printing `MAGIC-GROUP <group> <key> <n> <class>` per module key and `MAGIC-GROUP-BUNDLE <group> <key> <bundle> <module> <analysis_id> <n_significant>` per bundle, in the order of the params file; draws the significant genes of the `deseq2` bundles of the group `pseudobulk` and prints the R classes of the params values. |
| `06_groups_py.qmd` | The same in Python (Jupyter engine, kernel `magic-py-gpu-base`), with the `.h5ad` checkpoint of bundle `mock_py_gpu` (`MAGIC-STAGE-CELLS <n>`) as its ordinary bundle; the rows of the `deseq2` bundles are also returned as an HTML table. |
| `shared/magic_test_settings.yml` | A shared settings file (`"label"`, `"n_points"`), double-quoted YAML. |
| `shared/Zeta_notes.txt` | A second shared file whose name sorts before `magic_test_settings.yml` in the C locale (the record's order). |
| `primary/PRJ042.cells.tsv` | A two-line table staged as a primary input. |
| `bundles/no_manifest/PRJ042.mock_empty/` | A bundle directory without `manifest.json` (rejection test). |
| `bundles/duplicate_key/PRJ043.mock_py_gpu/manifest.json` | A second bundle with the module key `mock_py_gpu` (rejection test); a copy of the skeleton manifest. |

The notebooks follow the Jupytext-stable normal form: the front matter with the
`jupyter: jupytext: text_representation:` sub-block (`extension`, `format_name`) and the full
`kernelspec` block, chunk options only as `#|` lines (Quarto keys first, others in alphabetical
order), unquoted values, one blank line between blocks, one final newline. The `display_name`
of each `kernelspec` equals the deployed kernelspec's display name.

All files were written by hand; nothing here is generated.
