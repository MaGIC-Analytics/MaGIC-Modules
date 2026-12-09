# Fixtures of the DIFFERENTIAL_ANALYSIS tests

`genes_of_interest.txt`: two `gene_id` values, one per line, copied from the public SRP254919
count matrix of nf-core/test-datasets
(`modules/data/genomics/mus_musculus/rnaseq_expression/SRP254919.salmon.merged.gene_counts.top1000cov.tsv`;
GEO GSE147920, SRA SRP254919, Mus musculus):

| gene_id | gene_name |
|---|---|
| `ENSMUSG00000076613` | `Ighg2b` |
| `ENSMUSG00000067149` | `Jchain` |

They are the two genes with the smallest `padj` in the `hND6_vs_mCherry` table of the golden
`DESEQ2` bundle (`magic-testdata/rnaseq/de/golden/SRP254919.deseq2/`), so the requested-gene
figure of `DE_PLOTS` shows a visible effect. The file lets the contract test
(`contract.nf.test`) pass a real file as `ch_genes_of_interest`. Synthetic selection, public data.
