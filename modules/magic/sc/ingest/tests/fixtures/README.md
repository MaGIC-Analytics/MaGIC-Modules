# SC_INGEST module-local test fixtures

Fixtures for cases of `modules/magic/sc/ingest/tests/main.nf.test` that `magic-testdata` does
not hold. Everything here is synthetic or derived from `magic-testdata/scrnaseq/`; samples
`PRJ042_S31` to `PRJ042_S35` and `PRJ043_S01`. About 360 kB in all.

## Written by `make_fixtures.py`

Run in the module's container; numpy's generator seeded with 42 and a fixed label per stream,
gzip files without a name or time stamp, HDF5 datasets without modification times, so a rerun
gives byte-identical files. The script deletes and rewrites the folders and files below and
leaves the other two folders and this README alone:

```bash
WS=/path/to/workspace
F="$WS/magic-modules/modules/magic/sc/ingest/tests/fixtures"
docker run --rm --network none -u "$(id -u):$(id -g)" -v "$WS:$WS" -w "$F" \
  -e NUMBA_CACHE_DIR="$F/.numba" -e MPLCONFIGDIR="$F/.mpl" -e CUPY_CACHE_DIR="$F/.cupy" \
  ghcr.io/magic-analytics/magic-py-sc-core:1.0.0 python -I make_fixtures.py
rm -rf "$F/.numba" "$F/.mpl" "$F/.cupy"
```

The genes are the nine features of the placeholder matrices of `magic-testdata`
(`scrnaseq/pipeline/`): `PHG0001` to `PHG0008` (`GENE1` to `GENE6`, `MT-GENE7`, `MT-GENE8`)
and the transgene `PHTG0001` (`TRANSGENE1`).

| Path | Content | Used by |
|---|---|---|
| `same_counts/` | one capture `PRJ042_S31` of 10 cells in five forms: a 10x `.h5` (`/matrix` layout; the nine genes and two `Antibody Capture` features `CSP_A`, `CSP_B`), an MTX folder of the same (gzipped, three-column `features.tsv`), a count table of the nine genes (`gene_id`, `gene_symbol`, the barcodes), a Cell Ranger 2 `.h5` (one genome group `placeholder`) and an `.h5ad` whose counts are in `layers["counts"]` under a log-normalised float `X`, with `var` indexed by `gene_ids` and a `gene_symbols` column and one `obs` column | the same `X` and `var` from every reader; the velocity test |
| `velocity/PRJ042_S31_velocity/`, `velocity/PRJ042_S31.loom` | `spliced`, `unspliced` and `ambiguous` counts of `PRJ042_S31`, as `.mtx` files with `barcodes.tsv` and `features.tsv` and as a loom file (`layers/*`, `col_attrs/CellID`, `row_attrs/Accession`, `row_attrs/Gene`): barcodes in reverse order with two barcodes more, genes in reverse order with `PHG0099` more, so that only matching by ID gives the layers | velocity matrix beside a delivered matrix |
| `velocyto_barcodes/` | the velocity counts under the barcodes velocyto writes: `PRJ042_S31.velocyto.loom` (`PRJ042_S31:<16 bases>x`) and `two_samples.velocyto.loom` (the same barcodes under the prefixes `PRJ042_S31` and `PRJ042_S34`); the counts of `PRJ042_S31` as tables with bare barcodes (`PRJ042_S31.bare.counts.tsv`) and with every second barcode in GEM group 2 (`PRJ042_S31.two_gem_groups.counts.tsv`) | matching of velocyto barcodes and its stops |
| `h5ad_raw/` | `PRJ042_S31` as three `.h5ad` files without a counts layer: a log-normalised `X` cut to four genes in another order under the symbols `CUT<n>`, the nine genes in `.raw`, whose `X` holds the counts (`PRJ042_S31.raw_counts.h5ad`) or the normalised values (`PRJ042_S31.raw_normalised.h5ad`); `PRJ042_S31.raw_counts_no_x.h5ad` is the first without any `X` | counts from `.raw.X` with the features of `.raw.var`; the stop when no place holds counts |
| `no_called_cells/` | a capture `PRJ042_S35` of 6 background barcodes and no called cell: a filtered and a raw 10x `.h5`, MTX folder and `.h5ad`, and a `Solo.out` | empty filtered objects |
| `two_genomes.legacy.h5` | a Cell Ranger 2 `.h5` with the genome groups `placeholder_a` and `placeholder_b` | the stop on several genomes |
| `mouse_symbols.counts.tsv` | 2 cells, one count each; header `gene_symbol`, mouse symbols that the name rules must match and near misses (pseudogenes, kinases, `Mtor`, `Hbegf`) that they must not | the mouse name rules |
| `symbol_only_repeated.counts.tsv` | 6 cells; header `gene`, symbols only, `GENE2` twice (the third row is `GENE2` in place of `GENE3`) | renaming of repeated symbols |
| `duplicate_ids.counts.tsv` | 6 cells; `gene_id` `ENSG00000000001.1` to `ENSG00000000009.1`, the fourth row `ENSG00000000001.2`, so two rows share an ID once the version is removed | the stop on repeated IDs |
| `starsolo_own_filtering/Solo.out/` | a `Solo.out` of 16 whitelist barcodes (no `-1`): `GeneFull_Ex50pAS` `raw/` and `filtered/` (8 cells; 2 background barcodes of one count; 6 barcodes without counts), `Gene` `raw/` and its own `filtered/` (4 of the cells and one background barcode), `Velocyto/raw/` only (`spliced.mtx`, `unspliced.mtx`, `ambiguous.mtx`, the layout of STAR 2.7.11b); the raw barcodes of `Gene` and `Velocyto` are in reverse order; uncompressed, as STARsolo writes them; `GeneFull_Ex50pAS/Summary.csv` | the cells of `GeneFull_Ex50pAS/filtered` only; layers subset by barcode ID |
| `starsolo_cases/<case>/Solo.out/` | STARsolo outputs with gzipped matrices, barcodes and features, as a pipeline step that compresses them leaves them. `gzipped`: the files of `starsolo_own_filtering`. `low_valid_barcodes`: the same with 0.0847 of the reads with a valid barcode. The others follow what STAR 2.7.11b writes without a `filtered/` folder (6 barcodes of `PRJ042_S35`): `no_called_cells` (background counts, 0 cells), `no_reads` (0 reads, figures `nan` and `-nan`), `wrong_whitelist` (5,000 reads, 0 with a valid barcode) and `no_cell_filter` (`--soloCellFilter None`: no number of cells in `Summary.csv`), the last two with `GeneFull_Ex50pAS` only | reading a gzipped `Solo.out`; the valid-barcode floor; failed against empty captures |
| `starsolo_gene_order/Solo.out/` | the same with the first two genes of `Gene` swapped | the stop on another gene order |
| `placeholder_genes/genes.tsv`, `placeholder_genes/exogenous_features.txt` | a gene table in the gene-table step's columns: the placeholder genes without `PHG0006` and with `PHG0099` (in no matrix); `PHG0002` under the symbol `GENE2A`, which no matrix writes; versioned IDs `<id>.1` but the transgene's; the transgene `is_exogenous`; the list holds `PHTG0001` | the left join in both directions, the symbol taken from the table; IDs found by symbol |

## Derived from `magic-testdata/scrnaseq/pbmc_tiny/`

- `pbmc_tiny_genes/genes.tsv`, `pbmc_tiny_genes/exogenous_features.txt`: the gene table of
  the fixture's reference with the biotype filter, as the gene-table step of
  `magic-scrnaseq` writes it (64 genes, `uvGFP` exogenous), from `reference/genes.gtf.gz`
  with `reference/uvGFP.gtf` appended:
  `sc_reference.py genes --gtf <both GTFs joined> --filter-in-memory --added <file holding uvGFP>`.
  STARsolo's `expected/` and Cell Ranger's `cellranger_outs/` were counted on the unfiltered
  GTF, so their 112 features include 48 the table lacks.
- `cellranger_metrics/PRJ043_S01.metrics.json`: the `metrics.json` that the `cellranger/count`
  module writes for `cellranger_outs/PRJ043_S01/` (its helper's `metrics` command on that
  folder's `raw_feature_bc_matrix.h5` and `metrics_summary.csv`, chemistry `auto`, nothing
  forced).
