# PATHWAY module-local test fixtures

Small fixtures for the `PATHWAY` tests that `magic-testdata` does not hold (PLAN.md 14.1 item 9;
task 05 brief work item 9). Everything here is synthetic or derived from the public golden
`DESEQ2` bundle `magic-testdata/rnaseq/de/golden/SRP254919.deseq2/` (GEO GSE147920, mouse; see
that bundle's README). Total size about 40 KB; no file over 12 KB.

All files are written by one deterministic, standard-library script:

```bash
python3 make_fixtures.py <workspace>/magic-testdata/rnaseq/de/golden/SRP254919.deseq2/tables
```

It writes into this directory (no random numbers; gzip without a timestamp; `\n` line endings)
and prints the hand-computed values quoted below, which it derives by the rules of the task 05
brief (work item 5) independently of the module code.

"Golden table" below means `SRP254919.hND6_vs_mCherry.deseq2.results.tsv` (691 genes).

## custom_mouse.gmt and custom_mouse_ensembl.gmt (tests 4 and 5)

Five sets from the golden table; `custom_mouse.gmt` lists `gene_name` values (symbols),
`custom_mouse_ensembl.gmt` the same genes as `gene_id` values, every third member (positions
1, 4, 7, ... of each set) with a version suffix `.1` to `.9` that the module must strip.

| Set | Members |
|---|---|
| `CUSTOM_TOP_UP` | the 30 genes with the largest `stat` |
| `CUSTOM_TOP_DOWN` | the 30 genes with the smallest `stat` |
| `CUSTOM_SPREAD` | every 20th gene in `gene_id` order (positions 20, 40, ...; 34 genes) |
| `CUSTOM_TINY` | the first 3 genes in `gene_id` order (below `--min_size 5`; never in a result) |
| `CUSTOM_UP_DEGS` | the up DEGs of the golden table at `padj < 0.05` (`Ighg2b`, `Jchain`, `Igkc`, `Igha`; four genes whatever the fold-change cut, because every gene with `padj < 0.05` has `abs(log2FoldChange) > 1`) plus one padding gene, `Pou2af1` (the next gene by `stat`), so that the set reaches `--min_size 5` |

Hand-computed values:

- Test 5 `mapped_fraction` (Ensembl members against the three golden contrasts, which share the
  same 691 `gene_id` values): 96 distinct golden genes are members of at least one set, so
  `96 / 691 = 0.1389290882778582`.
- Test 4 (`--ora_min_degs 4`; the up list of `hND6_vs_mCherry` has 4 genes in the `custom` sets,
  so that combination is tested exactly at the minimum):
  `CUSTOM_UP_DEGS` is reported by ORA direction `up` with `padj < 0.05` in `hND6_vs_mCherry`
  (overlap 4 of 5).

## nomatch.gmt (test 7)

Two sets, `NOMATCH_SET_1` and `NOMATCH_SET_2`, of 15 members each, named `NOMATCH_0001` to
`NOMATCH_0030`. No golden gene matches, so `mapped_fraction` is 0 and the status is
`empty` / `no_mapped_genes`.

## mini_db/genesets.tsv.gz (test 6) and bad_key_db/genesets.tsv.gz (test 18)

A gene-set table in the PLAN.md 6.8 format (`db_key`, `collection`, `subcollection`, `gs_name`,
`ensembl_gene`, `gene_symbol`). Gene `n` has the synthetic Ensembl ID `ENSG9` followed by `n` in
10 digits (`ENSG90000000001`) and the symbol `TOYGENE<n>`. Rows sorted, 95 rows.

| `db_key` | Set | Genes |
|---|---|---|
| `toy_a` | `TOY_A_TOP` | 1 to 12, 61, 62 (enriched at the top of the ranking) |
| `toy_a` | `TOY_A_BOTTOM` | 49 to 60 (enriched at the bottom) |
| `toy_a` | `TOY_A_MIDDLE` | 22, 24, ..., 40 |
| `toy_b` | `TOY_B_UPPER` | 1, 3, ..., 19 |
| `toy_b` | `TOY_B_LOWER` | 42, 44, ..., 60 |
| `toy_b` | `TOY_B_MIDDLE` | 13 to 48 (so that every gene 1 to 62 is in the table) |
| `toy_b` | `TOY_B_SMALL` | 33, 34, 35 (below `--min_size 5`) |

`bad_key_db/genesets.tsv.gz` is the same table with the key `toy_a` renamed `toy.a`, which fails
the `db_key` pattern `^[a-z0-9_]{1,64}$` (PLAN.md 14.11 item 8).

## PRJ042.id_rules.deseq2.results.tsv (tests 6, 17, 18)

A synthetic DE table (PLAN.md 6.5 columns) for `mini_db`, 66 rows; with `meta.id = 'PRJ042'`
its contrast ID is `id_rules`. Regular gene `n` (1 to 60) has `stat = 9 - (n - 1) * 18 / 59`
(9 down to -9), `log2FoldChange = 0.35 * stat`, `lfcSE = 0.35`, `pvalue` two-sided normal,
`padj` Benjamini-Hochberg over the rows whose `padj` is not forced to `NA`,
`log2FoldChange_shrunk = 0.8 * log2FoldChange`. Its `gene_id` carries a version suffix
`.<n mod 7 + 1>` unless `n` is a multiple of 5.

| Row(s) | `gene_id` | `gene_name` | `stat` | Rule exercised |
|---|---|---|---|---|
| gene 5, first | `ENSG90000000005.1` | `TOYGENE5_LOW` | 2.0 | duplicate ID after version stripping, smaller absolute `stat` (dropped) |
| gene 5, second | `ENSG90000000005.2` | `TOYGENE5` | 7.78 | the duplicate that survives |
| gene 7, Ensembl | `ENSG90000000007.3` | `TOYGENE7_ENS` | 3.0 | mapped by Ensembl ID, smaller absolute `stat` (dropped) |
| gene 7, symbol | `TOYG00000000777` | `TOYGENE7` | 7.17 | unknown ID, mapped by symbol to the same gene, larger absolute `stat` (survives) |
| symbol fallback | `TOYG00000000061` | `TOYGENE61` | 5.5 | unknown ID, known symbol: mapped by symbol |
| case variant | `TOYG00000000062` | `toygene62` | 7.2 | differs from `TOYGENE62` only in case: stays unmapped |
| no match | `TOYG00000000901`, `TOYG00000000902` | `NOTINDB1`, `NOTINDB2` | 0.5, -0.4 | match nothing |
| `padj` NA | genes 28, 29, 30, 31 | | | outside the ORA universe |

Hand-computed values (test 6):

- 66 distinct `gene_id` values; 3 unmapped (case variant, two no-match rows);
  `mapped_fraction = 63 / 66 = 0.9545454545454546`.
- 61 genes kept after the duplicate rule; survivors `TOYGENE5` and `TOYGENE7` (visible in the
  `leading_edge` of `TOY_A_TOP` and the ORA `genes` of `TOY_A_TOP` direction `up`), and
  `TOYGENE61` mapped by symbol; `TOYGENE5_LOW`, `TOYGENE7_ENS` and `toygene62` appear nowhere.
- ORA `n_universe` for `toy_a` = 33: the kept genes with a non-NA `padj` that occur in a `toy_a`
  set (genes 1 to 12 and 61, 49 to 60, and 22 to 40 even without the `padj` NA genes 28 and 30).
- 22 up and 21 down DEGs among the kept genes at `--lfc_threshold 1` (`padj < 0.05`,
  `abs(log2FoldChange) >= 1`), 43 in all. Tests 6, 19 and 20 give `--lfc_threshold 1`
  explicitly (it was the default when this fixture was made; the default is now 0). `TOY_A_TOP` has direction `up`, `TOY_A_BOTTOM`
  direction `down`. Test 6 runs with `--ora_min_degs 0` (no minimum), so all three ORA lists
  are tested.
- ORA minimum (PLAN.md 14.14 item 2), counted per database as the ORA query size `n_query`: the
  genes of the DEG list that occur in that database's sets.

  | List | genes | in `toy_a` sets | in `toy_b` sets |
  |---|---|---|---|
  | up (genes 1 to 21, 61) | 22 | 13 (1 to 12, 61) | 15 (1, 3, ..., 11 and 13 to 21) |
  | down (genes 40 to 60) | 21 | 13 (40, 49 to 60) | 15 (40 to 48, 50, 52, ..., 60) |
  | all | 43 | 26 | 30 |

  Test 19 (`--ora_min_degs 13`): every combination is tested; `toy_a` up and down are exactly
  at the minimum. Test 20 (`--ora_min_degs 14`): `toy_a` up and down (13, one below) are skipped
  with the warnings `ora_skipped_few_degs:id_rules:toy_a:up` and `...:toy_a:down`, while the same
  lists are tested in `toy_b` (15).

## SRP254919.all_na.deseq2.results.tsv (test 9)

The first 50 golden genes in `gene_id` order with `gene_id`, `gene_name` and `baseMean` copied
and every other column `NA`. With `meta.id = 'SRP254919'` its contrast ID is `all_na`; GSEA is
skipped with the warning `gsea_skipped_no_finite_statistic:all_na` and both its tables are
header-only.

## alpha_band.gmt (test 16)

One set, `ALPHA_BAND`, of the golden genes with `0.05 <= padj < A` and
`abs(log2FoldChange) >= 1`, as Ensembl IDs, for `A` = the `--alpha` of test 16.

- `A` = **0.6**; `--lfc_threshold` is 1.0, given explicitly by test 16 (it was the default when this fixture was made); test 16 passes `--ora_min_degs 0`
  because the `custom` list holds only the 7 `ALPHA_BAND` genes. The brief's starting value 0.2 gives one
  gene (`Gm4737`) and `--lfc_threshold 0` does not add any (the golden table has no gene with
  `0.05 <= padj < 0.2` and `abs(log2FoldChange) < 1`); 0.6 is the first round value that gives at
  least 5.
- Set size **7**: `Gm4737` (padj 0.0949), `Prg2` and `Pou2af1` (0.2279), `Tac1` (0.5020), `Syt6`,
  `Ighm` and `Gm15651` (0.5276).
- Combination of test 16 whose smallest `padj` lies in `[0.05, A)`: contrast `batch_effect`,
  database `hallmark`, method GSEA, smallest `padj` 0.112405 (`HALLMARK_INFLAMMATORY_RESPONSE`);
  its dot plot `plots/SRP254919.batch_effect.hallmark.gsea_dotplot.{png,pdf}` is drawn only
  because the set cut is `--alpha`.
