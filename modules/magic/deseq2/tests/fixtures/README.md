# DESEQ2 module-local test fixtures

Fixtures for cases of `modules/magic/deseq2/tests/main.nf.test` that `magic-testdata` does not
hold (PLAN.md 14.1 item 9; task 15 Part B). Samples `PRJ042_S01` to `PRJ042_S05`.

## `salmon_every_gene_zero/`

Five Salmon quantification directories, each with only a `quant.sf` (all `TXIMPORT` reads), for
test "saccharomyces_cerevisiae - txi - every gene has a zero - fallback": a tximport input in
which every gene has a zero count in at least one sample, so DESeq2's median-of-ratios size
factors cannot be computed and `--sf_type ratio` falls back to `poscounts`.

Derivation: the nf-core test-datasets archive
`genomics/eukaryotes/saccharomyces_cerevisiae/salmon_results.tar.gz` (modules branch; the
archive the test "saccharomyces_cerevisiae - txi" downloads), 125 transcripts per sample.
Samples are renamed and nothing but the zeroed entries changes:

| Fixture | Source sample | sha256 of the source `quant.sf` |
|---|---|---|
| `PRJ042_S01` | `RAP1_IAA_30M_REP1` | `cb866c7c40b32634494cc7481ccae70cb28b61e18b22ccbc800e3ce01ce754c1` |
| `PRJ042_S02` | `RAP1_UNINDUCED_REP1` | `3a863259cdc879cfb3a044675a5d64013d5c9c1b02cbd7be594e47c5119d6d23` |
| `PRJ042_S03` | `RAP1_UNINDUCED_REP2` | `e40fe5aa63560f525e4b46a92d8b3ffc0490e6678793bf7ce8d42db2b2ae7f18` |
| `PRJ042_S04` | `WT_REP1` | `6fbe842669db7d19a071f72c10ff38655e06f6392be6fabd2300db88e005983f` |
| `PRJ042_S05` | `WT_REP2` | `73e3943da1ca79c4f53575fa4c00e8b45c1fc86f5d40f5010c842e9a1132ff3b` |

Zeroing rule: transcript `i` (0-based, `quant.sf` order) has `TPM` `0.000000` and `NumReads`
`0.000` in fixture sample number `i mod 5` (0 = `PRJ042_S01`). With the identity `tx2gene`
the test writes, every gene then has a zero in at least one sample. `Length` and
`EffectiveLength` are unchanged; the TPM columns no longer sum to one million, which DESeq2 does
not use (`countsFromAbundance` is `no`). Written by `make_fixtures.py` (standard library,
deterministic; it deletes and rewrites `salmon_every_gene_zero/`):

```bash
WS=/path/to/workspace
SRC=/path/to/unpacked/salmon_results     # holds RAP1_IAA_30M_REP1/ ... WT_REP2/
PY_IMG=community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41
F="$WS/magic-modules/modules/magic/deseq2/tests/fixtures"
docker run --rm -u "$(id -u):$(id -g)" -v "$WS:$WS" -v "$SRC:$SRC:ro" -w "$F" "$PY_IMG" python make_fixtures.py "$SRC"
```

Size: five files of about 5 KB.

### Expected size factors (direct DESeq2 call)

The test checks the module's `size_factors.tsv` (relative tolerance 1e-9) against the values of
a direct `DESeq2::estimateSizeFactors(dds, type = "poscounts")` on the same dataset, computed in
`magic-r-de:1.0.1` (DESeq2 1.50.2) on 2026-12-11: the module's `test.txi.rds` restricted to the
75 genes the module keeps (`rownames()` of its `test.dds.rds`), then

```r
s <- sprintf("PRJ042_S%02d", 1:5)
dds <- DESeqDataSetFromTximport(txi, data.frame(row.names = s, condition = factor(c("C", "B", "B", "A", "A"))), ~condition)
direct <- estimateSizeFactors(dds, type = "poscounts")
l <- assay(direct, "avgTxLength"); l <- l / exp(rowMeans(log(l)))
r <- colMeans(log(normalizationFactors(direct) / l)); exp(r - mean(r))
```

The normalization factors of `direct` equal those in the module's `test.dds.rds` exactly
(largest relative difference 0). With an `avgTxLength` assay DESeq2 stores normalization factors
`nf[g, s] = l[g, s] * sf[s] / G[g]`, so the last line reads the size factors `sf` (geometric
mean 1) back from them, as the module does for the table:

| Sample | size factor |
|---|---|
| `PRJ042_S01` | 0.812172971844420 |
| `PRJ042_S02` | 0.957644430223366 |
| `PRJ042_S03` | 1.932740083653777 |
| `PRJ042_S04` | 1.086127253629940 |
| `PRJ042_S05` | 0.612481556236746 |

The counts-only cases (a sparse synthetic matrix, an invalid `--sf_type`) need no file: the
tests write their matrices into the launch directory.
