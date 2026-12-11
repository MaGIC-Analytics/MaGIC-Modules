# STRING_PPI test fixtures (synthetic)

Every file here is **synthetic**: invented gene identifiers (`ENSG999…`, `ENSG888…`) and gene
names (`TOYA` …), written by hand for the `string/ppi` module tests (task 06 brief, work item 8;
PLAN.md 14.1 item 9). No real expression data, no real STRING content. The `.gz` files were
written with the host `gzip -n` (no name or timestamp), so they are byte-stable.

## DE tables

`toy.contrast_a.deseq2.results.tsv`: 16 rows in the PLAN.md 6.5 column order (`gene_id`,
`gene_name`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`,
`log2FoldChange_shrunk`), `NA` written as `NA`. `contrast_a.deseq2.results.tsv` and
`toy.contrast+b.deseq2.results.tsv` are byte-identical copies, used for the duplicate-ID test
(`meta.id = 'toy'` gives `contrast_a` twice) and the invalid-ID test (`contrast+b` fails
`^[A-Za-z0-9_.-]{1,64}$`).

| gene_id | gene_name | log2FoldChange | stat | padj | DEG at `--lfc_threshold 1`? | Purpose |
|---|---|---|---|---|---|---|
| `ENSG99900000001.3` | TOYA | 3 | 10 | 1e-10 | yes | versioned ID, matched by Ensembl ID after stripping `.3` |
| `ENSG99900000002.1` | TOYB | -2.5 | -8.33333 | 1e-09 | yes | versioned ID, down |
| `ENSG99900000003` | TOYC | 2 | 6.66667 | 1e-08 | yes | unversioned ID |
| `ENSG99900000104` | TOYD | 2.2 | 6.28571 | 1e-07 | yes | ID not in the nodes table: **symbol fallback** to `TOYD`, which the nodes table pairs with `ENSG99900000004` and `ENSG99900000094`; the alphabetically first, `ENSG99900000004`, is used |
| `ENSG99900000005.2` | TOYE | 2.1 | 5.25 | 1e-06 | yes | **duplicate node** (strips to `ENSG99900000005`), smaller absolute `stat`: dropped |
| `ENSG99900000005.7` | TOYE2 | -2.4 | -9.23077 | 2e-06 | yes | **duplicate node**, larger absolute `stat`: kept (it comes second in the file) |
| `ENSG99900000012` | TOYL | 1.5 | 3.75 | 1e-04 | yes | tie row **C** (listed before B in the file) |
| `ENSG99900000013` | TOYM | 3.5 | 3.88889 | 1e-04 | yes | tie row **A**: largest absolute log2FoldChange, alphabetically last `gene_id` of the three |
| `ENSG99900000011` | TOYK | -1.5 | -3.75 | 1e-04 | yes | tie row **B**: same absolute log2FoldChange as C, `gene_id` sorts before C's |
| `ENSG99900000014` | TOYN | -1.2 | -3.42857 | 1e-03 | yes | DEG that maps to nothing (neither ID nor symbol in the nodes table) |
| `ENSG99900000015` | TOYO | 1.1 | 3.66667 | 5e-03 | yes | DEG; its pair with TOYC is listed in both directions in the edges table |
| `ENSG99900000007` | TOYG | 0.5 | 5 | 0.01 | no (yes at the default 0) | significant but `|log2FoldChange| < 1` |
| `ENSG99900000009` | TOYI | 2 | 2 | 0.2 | no | large fold change, not significant |
| `ENSG99900000006` | TOYF | 0.1 | 0.5 | 0.9 | no | background |
| `ENSG99900000010` | TOYJ | -0.2 | -0.5 | 0.95 | no | background |
| `ENSG99900000008` | TOYH | 4 | 1.33333 | NA | no | `padj` is `NA` |

DEG rule with `--lfc_threshold 1` (the module default before task 12c, given explicitly by the
tests that use the hand-computed values below): `padj < 0.05` and `|log2FoldChange| >= 1`. Eleven
rows are DEGs. At the module default `--lfc_threshold 0` (PLAN.md 14.17 item 6) TOYG is a twelfth
DEG (rank 12 by `padj`); it maps to node 07, which has no edge at or above 700, so the custom
network gains one unconnected node (`n_degs` 12, `n_selected` 12, `n_mapped` 11, 10 nodes,
`mapped_fraction` 11/12, edges unchanged; test `custom string_db - default threshold 0`).
With TOYG's `log2FoldChange` set to 0 it is no DEG at the default (test `zero fold change is not
a DEG`).
Their rank order (PLAN.md 14.8 item 7: `padj` ascending, then `|log2FoldChange|` descending, then
`gene_id`): `…001.3`, `…002.1`, `…003`, `…104`, `…005.2`, `…005.7`, **A** `…013`, **B** `…011`,
**C** `…012`, `…014`, `…015`.

## STRING directories

`string_db_custom/nodes.tsv.gz` (`string_id`, `ensembl_gene`, `gene_symbol`): nodes
`ENSG999000000NN` for NN = 01, 02, 03, 04, 05, 06, 07, 11, 12, 13, 15, 20 (symbols TOYA, TOYB,
TOYC, TOYD, TOYE, TOYF, TOYG, TOYK, TOYL, TOYM, TOYO, TOYT), plus `ENSG99900000094` with the
symbol TOYD again (the symbol tie-break). String IDs are `9999.ENSP999000000NN`.

`string_db_custom/edges.tsv.gz` (`ensembl_gene_a`, `ensembl_gene_b`, `combined_score`):

| a | b | score | note |
|---|---|---|---|
| 01 | 02 | 900 | |
| 01 | 03 | 750 | |
| 02 | 04 | 820 | reaches the symbol-fallback gene |
| 03 | 05 | 710 | reaches the kept duplicate |
| 03 | 15 | 720 | the same pair is listed again in the other direction |
| 15 | 03 | 760 | other direction; the module keeps the highest score, 760 |
| 11 | 13 | 800 | tie rows B and A |
| 12 | 13 | 650 | below 700 (C and A) |
| 04 | 05 | 500 | below 700 |
| 01 | 20 | 450 | below 700, node 20 is not a DEG |
| 02 | 94 | 600 | below 700; node 94 is never used, because TOYD resolves to 04 |

Every pair at or above 700 joins two mapped DEGs, so "the fixture's pairs at or above 700" and
"the pairs at or above 700 between mapped genes" are the same six pairs.

`string_db_nomatch/`: two nodes `ENSG88800000001` (`NOMATCH1`) and `ENSG88800000002`
(`NOMATCH2`) and one edge between them (900); no toy gene matches by ID or symbol.
`string_db_incomplete/`: a copy of `string_db_custom/edges.tsv.gz` and no `nodes.tsv.gz`.

## Hand-computed expectations

### `string_ppi - custom string_db` (`meta.id = 'toy'`, `--species other --lfc_threshold 1`, defaults otherwise)

- Contrast ID `contrast_a`. All eleven DEGs are selected (`--top_n` 100).
- Mapped: every selected gene except `ENSG99900000014`; both `…005.2` and `…005.7` count as
  mapped. `mapped_fraction` = 10 distinct mapped `gene_id`s / 11 distinct selected `gene_id`s
  = **10/11 = 0.909090…**
- Node table: 9 rows (the dropped duplicate `…005.2` is not a node). `ENSG99900000104` has
  `matched_by = symbol` and `ensembl_gene = ENSG99900000004`; `ENSG99900000005.7` has
  `ensembl_gene = ENSG99900000005`.
- Edge table, exactly these six rows (`gene_id_a < gene_id_b`, sorted):

  | gene_id_a | gene_id_b | combined_score |
  |---|---|---|
  | `ENSG99900000001.3` | `ENSG99900000002.1` | 900 |
  | `ENSG99900000001.3` | `ENSG99900000003` | 750 |
  | `ENSG99900000002.1` | `ENSG99900000104` | 820 |
  | `ENSG99900000003` | `ENSG99900000005.7` | 710 |
  | `ENSG99900000003` | `ENSG99900000015` | 760 |
  | `ENSG99900000011` | `ENSG99900000013` | 800 |

- Summary row: `n_degs` 11, `n_selected` 11, `n_mapped` 10, `n_nodes_connected` 8 (all nodes
  except C, `ENSG99900000012`), `n_edges` 6, `status` `ok`.

### `string_ppi - top_n ranks by padj, absolute log2FoldChange, gene_id`

- Use **`--top_n 8`**: the six DEGs with `padj` below 1e-4 plus two of the three tied rows.
- Selected: `…001.3`, `…002.1`, `…003`, `…104`, `…005.2`, `…005.7`, A `…013`, B `…011`
  (C `…012` is cut).
- The node table then holds exactly these seven `gene_id`s: `ENSG99900000001.3`,
  `ENSG99900000002.1`, `ENSG99900000003`, `ENSG99900000104`, `ENSG99900000005.7`,
  `ENSG99900000013`, `ENSG99900000011` (A and B present, C absent; `…005.2` lost to its
  duplicate). The summary row has `n_selected` 8; `mapped_fraction` is 8/8 = 1.
