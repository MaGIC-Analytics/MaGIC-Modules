# GSVA test fixtures (synthetic gene sets over public mouse genes)

Small fixtures for the `gsva` module tests (task 06 brief, work item 8; PLAN.md 14.1 item 9).
The gene sets are **synthetic**: invented set names (`TOYA_SET1` …, `CUSTOM_SET1` …) whose
members are genes taken from the golden VST matrix
`magic-testdata/rnaseq/de/golden/SRP254919.deseq2/tables/SRP254919.vst.tsv` (public data,
GEO GSE147920 / SRA SRP254919, 691 genes, rows sorted by `gene_id`, every `gene_name` unique).
The `.gz` files were written with the host `gzip -n` (no name or timestamp).

## Gene selection

`g[i]` is data row `9 * i` (0-based) of the golden VST, for `i` = 0 to 73 (74 genes spread over
the matrix; `g[0]` is `ENSMUSG00000000305` / `Cdh4`).

| Fixture | Content |
|---|---|
| `geneset_db_custom/genesets.tsv.gz` | columns `db_key`, `collection` (`TOY`), `subcollection` (empty), `gs_name`, `ensembl_gene` (the VST `gene_id`), `gene_symbol` (the VST `gene_name`); sorted rows. `toy_a`: `TOYA_SET1` = g[0..11], `TOYA_SET2` = g[12..23], `TOYA_SET3` = g[24..35] (12 genes each). `toy_b`: `TOYB_SET1` = g[30..43] (14 genes, overlapping `TOYA_SET3`), `TOYB_SET2` = g[44..55] (12 genes in no `toy_a` set and no GMT set). 62 rows. |
| `geneset_db_badkey/genesets.tsv.gz` | the `toy_a` rows of `geneset_db_custom/` with `db_key` rewritten to `Toy.A` (fails `^[a-z0-9_]{1,64}$` by its capitals and its dot) |
| `custom_sets.gmt` | `CUSTOM_SET1` = g[56..67], `CUSTOM_SET2` = g[0..5] + g[68..73] (12 genes each), as gene symbols; description field `synthetic test set` |
| `custom_sets_ensembl.gmt` | the same two sets as `ENSMUSG` IDs; the first member of `CUSTOM_SET1` carries the version suffix `.4` (`ENSMUSG00000059187.4`) |
| `dup.vst.tsv` | the golden VST with one row inserted as the first data row: `gene_id` `ENSMUSG00000000305.9`, `gene_name` `Cdh4` (a duplicate of `TOYA_SET1` member g[0]; both rows get the key `ENSMUSG00000000305`), values = the original values moved halfway to their mean (`(v + mean) / 2`, 6 significant digits), so its variance (0.1432) is a quarter of the original row's (0.5728). Every other line is byte-identical to the golden file. |
| `expected/SRP254919.toy_a.gsva_scores.tsv` | the `toy_a` score table the module wrote for the **unmodified** golden VST and metadata with `geneset_db_custom/`, no GMT and `--species other --dbs toy_a` (default `--method gsva`, sizes 10 to 500, 2 CPUs), copied from that run (2026-12-08, image `magic-r-enrich:1.0.0`); reproduced byte for byte on `magic-r-enrich:1.0.1` (task 15, 2026-12-11), the image the module now names. The duplicate-row test must reproduce it byte for byte. |

## Hand-computed `mapped_fraction`

Test `gsva - custom geneset_db and gmt` (golden VST, `geneset_db_custom/`, `custom_sets.gmt`,
`--species other --dbs toy_a --gmt_id_type symbol`). Matching uses the whole table before the
`--dbs` filter, plus the GMT members:

- `toy_a` covers g[0..35], `toy_b` covers g[30..55], the GMT covers g[0..5] and g[56..73];
  the union is g[0..73], **74 distinct genes**, all present in the matrix and matched by their
  Ensembl ID (table) or symbol (GMT).
- `mapped_fraction` = 74 / 691 = **0.107091172214182** (691 matrix rows).

For reference: `gsva - gmt with ensembl ids` maps the 24 GMT genes, 24 / 691 = 0.0347323;
`gsva - gmt id type mismatch maps nothing` maps 0 (the Ensembl IDs are compared with gene
names).
