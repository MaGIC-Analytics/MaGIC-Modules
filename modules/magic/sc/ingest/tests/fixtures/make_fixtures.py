#!/usr/bin/env python3
"""Write the synthetic SC_INGEST fixtures beside this script (see README.md).

Usage: python3 make_fixtures.py   (in the module's container: needs numpy, scipy, h5py, anndata)

Deterministic: every random stream is numpy's default generator seeded with 42 and a fixed
label; text files are written with fixed line endings, gzip files without a name or time stamp,
HDF5 files without time stamps. The script deletes and rewrites the folders it owns; it does not
touch pbmc_tiny_genes/, cellranger_metrics/ or README.md.
"""
import gzip
import io
import pathlib
import shutil
import zlib

import anndata
import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

HERE = pathlib.Path(__file__).resolve().parent
OWNED = [
    "same_counts", "velocity", "symbol_only_repeated.counts.tsv", "duplicate_ids.counts.tsv",
    "starsolo_own_filtering", "starsolo_gene_order", "placeholder_genes", "h5ad_raw",
    "velocyto_barcodes", "no_called_cells", "two_genomes.legacy.h5", "mouse_symbols.counts.tsv",
    "starsolo_cases",
]

# the nine features of the placeholder matrices of magic-testdata (scrnaseq/pipeline): the
# eight genome genes and the transgene, with two surface proteins after them
GENES = [
    ("PHG0001", "GENE1"), ("PHG0002", "GENE2"), ("PHG0003", "GENE3"), ("PHG0004", "GENE4"),
    ("PHG0005", "GENE5"), ("PHG0006", "GENE6"), ("PHG0007", "MT-GENE7"), ("PHG0008", "MT-GENE8"),
    ("PHTG0001", "TRANSGENE1"),
]
PROTEINS = [("CSP_A", "CSP_A"), ("CSP_B", "CSP_B")]
RATES = [3.0, 2.0, 1.5, 1.0, 0.8, 0.5, 0.4, 0.3, 1.2]


def rng(label):
    return np.random.default_rng([42, zlib.crc32(label.encode())])


def barcodes(label, n, suffix="-1"):
    r = rng("barcodes:" + label)
    seen = set()
    while len(seen) < n:
        seen.add("".join(r.choice(list("ACGT"), 16)))
    return [b + suffix for b in sorted(seen)]


def counts(label, n_cells, rates):
    """cells x features int32, every cell with at least one count."""
    r = rng("counts:" + label)
    rows = []
    while len(rows) < n_cells:
        row = r.poisson(rates)
        if row.sum() > 0:
            rows.append(row)
    return np.array(rows, dtype=np.int32)


def write_gz(path, text):
    raw = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as handle:
        handle.write(text.encode("utf-8"))
    path.write_bytes(raw.getvalue())


def write_text(path, text):
    if path.name.endswith(".gz"):
        write_gz(path, text)
    else:
        path.write_text(text, encoding="utf-8")


def mtx_text(cells_by_features):
    """Matrix Market text of the features x barcodes transpose (integer, general)."""
    buffer = io.BytesIO()
    scipy.io.mmwrite(buffer, sp.coo_matrix(np.asarray(cells_by_features).T), field="integer")
    return buffer.getvalue().decode("utf-8")


def write_mtx_folder(folder, cells, features, matrix, gz=True, prefix="", feature_types=True):
    folder.mkdir(parents=True)
    ext = ".gz" if gz else ""
    write_text(folder / f"{prefix}matrix.mtx{ext}", mtx_text(matrix))
    write_text(folder / f"{prefix}barcodes.tsv{ext}", "".join(b + "\n" for b in cells))
    lines = [f"{i}\t{n}\t{t}\n" if feature_types else f"{i}\t{n}\n" for i, n, t in features]
    write_text(folder / f"{prefix}features.tsv{ext}", "".join(lines))


def dataset(group, name, data):
    """A dataset without modification times, so that rewritten files are byte-identical."""
    group.create_dataset(name, data=data, track_times=False)


def write_10x_h5(path, cells, features, matrix):
    """10x feature-barcode HDF5 in the /matrix layout of Cell Ranger 3 and later."""
    csc = sp.csc_matrix(np.asarray(matrix).T)
    with h5py.File(path, "w", track_order=False) as h5:
        h5.attrs["chemistry_description"] = "Single Cell 3' v3 (polyA)"
        h5.attrs["filetype"] = "matrix"
        h5.attrs["software_version"] = "11.0.0"
        h5.attrs["version"] = 2
        g = h5.create_group("matrix")
        dataset(g, "barcodes", data=np.array(cells, dtype="S"))
        dataset(g, "data", data=csc.data.astype(np.int32))
        dataset(g, "indices", data=csc.indices.astype(np.int64))
        dataset(g, "indptr", data=csc.indptr.astype(np.int64))
        dataset(g, "shape", data=np.array(csc.shape, dtype=np.int32))
        f = g.create_group("features")
        dataset(f, "id", data=np.array([x[0] for x in features], dtype="S"))
        dataset(f, "name", data=np.array([x[1] for x in features], dtype="S"))
        dataset(f, "feature_type", data=np.array([x[2] for x in features], dtype="S"))
        dataset(f, "genome", data=np.array(["placeholder" if x[2] == "Gene Expression" else "" for x in features], dtype="S"))
        dataset(f, "_all_tag_keys", data=np.array(["genome"], dtype="S"))


def write_legacy_h5(path, cells, genes, matrix, genome="placeholder", mode="w"):
    """10x HDF5 in the layout of Cell Ranger 2 (/<genome>/genes, gene_names, ...); mode "a" adds
    a second genome to the file."""
    csc = sp.csc_matrix(np.asarray(matrix).T)
    with h5py.File(path, mode) as h5:
        g = h5.create_group(genome)
        dataset(g, "barcodes", data=np.array(cells, dtype="S"))
        dataset(g, "data", data=csc.data.astype(np.int32))
        dataset(g, "indices", data=csc.indices.astype(np.int64))
        dataset(g, "indptr", data=csc.indptr.astype(np.int64))
        dataset(g, "shape", data=np.array(csc.shape, dtype=np.int32))
        dataset(g, "genes", data=np.array([x[0] for x in genes], dtype="S"))
        dataset(g, "gene_names", data=np.array([x[1] for x in genes], dtype="S"))


def table_text(cells, genes, matrix, header=("gene_id", "gene_symbol")):
    lines = ["\t".join(list(header) + cells)]
    for j, gene in enumerate(genes):
        keys = list(gene[: len(header)])
        lines.append("\t".join(keys + [str(int(v)) for v in np.asarray(matrix)[:, j]]))
    return "\n".join(lines) + "\n"


def same_counts():
    """One capture of 10 cells as a 10x .h5 (genes and two surface proteins), an MTX folder
    (the same), a gene table (genes only), a Cell Ranger 2 .h5 and an .h5ad whose counts are in
    layers["counts"] under a normalised X: every reader must give the same X and var."""
    out = HERE / "same_counts"
    out.mkdir()
    cells = barcodes("PRJ042_S31", 10)
    genes = counts("PRJ042_S31", 10, RATES)
    proteins = counts("PRJ042_S31:csp", 10, [20.0, 5.0])
    features = [(i, n, "Gene Expression") for i, n in GENES] + [(i, n, "Antibody Capture") for i, n in PROTEINS]
    both = np.hstack([genes, proteins])
    write_10x_h5(out / "PRJ042_S31.filtered_feature_bc_matrix.h5", cells, features, both)
    write_mtx_folder(out / "PRJ042_S31_filtered_feature_bc_matrix", cells, features, both)
    write_text(out / "PRJ042_S31.counts.tsv.gz", table_text(cells, GENES, genes))
    write_legacy_h5(out / "PRJ042_S31.legacy.h5", cells, GENES, genes)
    normalised = np.log1p(genes / genes.sum(axis=1, keepdims=True) * 1e4).astype(np.float32)
    adata = anndata.AnnData(
        X=sp.csr_matrix(normalised),
        obs=pd.DataFrame({"cluster": ["a"] * 5 + ["b"] * 5}, index=pd.Index(cells, name="barcode")),
        var=pd.DataFrame({"gene_symbols": [n for _i, n in GENES]}, index=pd.Index([i for i, _n in GENES], name="gene_ids")),
        layers={"counts": sp.csr_matrix(genes)},
    )
    adata.write_h5ad(out / "PRJ042_S31.h5ad")
    return cells, genes


def h5ad_raw(cells, genes):
    """The capture of same_counts() as an .h5ad without a counts layer, its log-normalised X cut
    to four genes in another order under other symbols, the nine genes in raw: once with the
    counts in raw.X, once with the normalised values there as well, and once with the counts in
    raw.X and no X at all."""
    out = HERE / "h5ad_raw"
    out.mkdir()
    normalised = np.log1p(genes / genes.sum(axis=1, keepdims=True) * 1e4).astype(np.float32)
    var = pd.DataFrame({"gene_symbols": [n for _i, n in GENES]}, index=pd.Index([i for i, _n in GENES], name="gene_ids"))
    cut = [6, 2, 1, 0]
    for name, values in (("counts", genes.astype(np.float32)), ("normalised", normalised)):
        adata = anndata.AnnData(
            X=sp.csr_matrix(normalised[:, cut]),
            obs=pd.DataFrame(index=pd.Index(cells, name="barcode")),
            var=pd.DataFrame({"gene_symbols": [f"CUT{i}" for i in cut]}, index=var.index[cut]),
        )
        adata.raw = anndata.AnnData(X=sp.csr_matrix(values), obs=adata.obs.copy(), var=var.copy())
        adata.write_h5ad(out / f"PRJ042_S31.raw_{name}.h5ad")
        if name == "counts":
            adata.X = None
            adata.write_h5ad(out / "PRJ042_S31.raw_counts_no_x.h5ad")


def velocity(cells, genes_matrix):
    """Spliced, unspliced and ambiguous counts of the same capture, as a folder and as a loom
    file: barcodes in another order with two barcodes more, genes in another order with one
    gene more, so that only matching by barcode and gene ID gives the layers."""
    out = HERE / "velocity"
    out.mkdir()
    extra_cells = barcodes("PRJ042_S31:other", 2)
    all_cells = list(reversed(cells)) + extra_cells
    genes = list(reversed(GENES)) + [("PHG0099", "GENE99")]
    ids = [i for i, _n in genes]
    layers = {}
    for k, layer in enumerate(("spliced", "unspliced", "ambiguous")):
        layers[layer] = counts(f"PRJ042_S31:{layer}", len(all_cells), [2.0 - 0.5 * k] * len(genes))
    velocyto_barcodes(cells, all_cells, genes_matrix, ids, genes, layers)
    folder = out / "PRJ042_S31_velocity"
    folder.mkdir()
    for layer, matrix in layers.items():
        write_text(folder / f"{layer}.mtx", mtx_text(matrix))
    write_text(folder / "barcodes.tsv", "".join(b + "\n" for b in all_cells))
    write_text(folder / "features.tsv", "".join(f"{i}\t{n}\tGene Expression\n" for i, (_g, n) in zip(ids, genes)))
    write_loom(out / "PRJ042_S31.loom", all_cells, ids, genes, layers)


def write_loom(path, cells, ids, genes, layers):
    with h5py.File(path, "w") as h5:
        dataset(h5, "matrix", data=layers["spliced"].T)
        lg = h5.create_group("layers")
        for layer, matrix in layers.items():
            dataset(lg, layer, data=matrix.T)
        dataset(h5.create_group("col_attrs"), "CellID", data=np.array(cells, dtype="S"))
        rows = h5.create_group("row_attrs")
        dataset(rows, "Accession", data=np.array(ids, dtype="S"))
        dataset(rows, "Gene", data=np.array([n for _i, n in genes], dtype="S"))


def velocyto_barcodes(cells, all_cells, genes_matrix, ids, genes, layers):
    """The velocity counts under the barcodes velocyto writes (<sample>:<16 bases>x), in a loom
    file of one sample and in one of two samples with the same barcodes, and the counts of the
    capture as tables with bare barcodes and with the barcodes of two GEM groups (-1, -2)."""
    out = HERE / "velocyto_barcodes"
    out.mkdir()
    bare = [b[:-2] for b in all_cells]
    write_loom(out / "PRJ042_S31.velocyto.loom", [f"PRJ042_S31:{b}x" for b in bare], ids, genes, layers)
    twice = {layer: np.vstack([matrix, matrix]) for layer, matrix in layers.items()}
    names = [f"{s}:{b}x" for s in ("PRJ042_S31", "PRJ042_S34") for b in bare]
    write_loom(out / "two_samples.velocyto.loom", names, ids, genes, twice)
    write_text(out / "PRJ042_S31.bare.counts.tsv", table_text([b[:-2] for b in cells], GENES, genes_matrix))
    groups = [b if k % 2 == 0 else b[:-2] + "-2" for k, b in enumerate(cells)]
    write_text(out / "PRJ042_S31.two_gem_groups.counts.tsv", table_text(groups, GENES, genes_matrix))


def no_called_cells():
    """A capture of 6 background barcodes and no called cell, as every source with a cell list
    of its own can deliver it: a filtered and a raw 10x .h5, MTX folder and .h5ad, and a
    Solo.out."""
    out = HERE / "no_called_cells"
    out.mkdir()
    cells = barcodes("PRJ042_S35", 6)
    features = [(i, n, "Gene Expression") for i, n in GENES]
    raw = counts("PRJ042_S35", 6, [0.2] * len(GENES))
    none = np.zeros((0, len(GENES)), dtype=np.int32)
    write_10x_h5(out / "filtered.h5", [], features, none)
    write_10x_h5(out / "raw.h5", cells, features, raw)
    write_mtx_folder(out / "filtered_mtx", [], features, none)
    write_mtx_folder(out / "raw_mtx", cells, features, raw)
    var = pd.DataFrame({"gene_symbol": [n for _i, n in GENES]}, index=pd.Index([i for i, _n in GENES], name="gene_id"))
    for name, names, matrix in (("filtered", [], none), ("raw", cells, raw)):
        obs = pd.DataFrame(index=pd.Index(names, name="barcode", dtype=object))
        anndata.AnnData(X=sp.csr_matrix(matrix), obs=obs, var=var).write_h5ad(out / f"{name}.h5ad")
    bare = [b[:-2] for b in cells]
    solo = out / "Solo.out"
    write_mtx_folder(solo / "GeneFull_Ex50pAS" / "filtered", [], features, none, gz=False)
    write_mtx_folder(solo / "GeneFull_Ex50pAS" / "raw", bare, features, raw, gz=False)
    write_mtx_folder(solo / "Gene" / "raw", bare, features, raw, gz=False)
    velo = solo / "Velocyto" / "raw"
    velo.mkdir(parents=True)
    write_text(velo / "barcodes.tsv", "".join(b + "\n" for b in bare))
    write_text(velo / "features.tsv", "".join(f"{i}\t{n}\t{t}\n" for i, n, t in features))
    for layer in ("spliced", "unspliced", "ambiguous"):
        write_text(velo / f"{layer}.mtx", mtx_text(raw))


# Mouse symbols for the name rules: what each flag must match, and near misses it must not.
MOUSE_SYMBOLS = (
    ["mt-Nd1", "mt-Co1", "Mtor", "Mt1"]
    + ["Rpl13a", "Rps4x", "Rpl36al", "Rpl7l1", "Rps27a", "Rplp0", "Rpsa"]
    + ["Rpl10-ps3", "Rps6ka1", "Mrpl1", "Mrps5", "Rplp0-ps1", "Rpsa-ps10"]
    + ["Hba-a1", "Hba-a2", "Hba-x", "Hbb-bs", "Hbb-bt", "Hbb-b1", "Hbb-b2", "Hbb-y", "Hbb-bh1", "Hbb-bh2", "Hbq1a", "Hbq1b"]
    + ["Hba-ps3", "Hba-ps4", "Hbb-ps", "Hbegf", "Hbs1l", "Hbp1"]
    + ["Malat1", "Neat1"]
)


def tables():
    cells = barcodes("PRJ042_S32", 6)
    matrix = counts("PRJ042_S32", 6, RATES)
    # a symbol-only table whose symbols repeat: GENE2 twice
    symbols = [(n,) for _i, n in GENES]
    symbols[2] = ("GENE2",)
    write_text(HERE / "symbol_only_repeated.counts.tsv", table_text(cells, symbols, matrix, header=("gene",)))
    # a table whose gene IDs repeat once the version is removed
    ids = [(f"ENSG{k:011d}.1", n) for k, (_i, n) in enumerate(GENES, start=1)]
    ids[3] = ("ENSG00000000001.2", ids[3][1])
    write_text(HERE / "duplicate_ids.counts.tsv", table_text(cells, ids, matrix))
    symbols = [(s,) for s in MOUSE_SYMBOLS]
    write_text(HERE / "mouse_symbols.counts.tsv", table_text(cells[:2], symbols, np.ones((2, len(symbols))), header=("gene_symbol",)))
    # a Cell Ranger 2 .h5 of two genomes
    for genome, mode in (("placeholder_a", "w"), ("placeholder_b", "a")):
        write_legacy_h5(HERE / "two_genomes.legacy.h5", cells, GENES, matrix, genome=genome, mode=mode)


def solo_out(root, order_gene=False, gz=False, valid="0.98"):
    """A Solo.out folder whose features are cell-filtered each on its own: Gene/filtered holds
    other barcodes than GeneFull_Ex50pAS/filtered, Velocyto has no filtered folder, and the raw
    barcodes of Gene and Velocyto are in another order than those of GeneFull_Ex50pAS. gz gives
    the files a pipeline step that compresses STARsolo's output leaves; valid is the summary's
    fraction of reads with a valid barcode."""
    solo = root / "Solo.out"
    ext = ".gz" if gz else ""
    raw_cells = barcodes("PRJ042_S33", 16, suffix="")
    full = counts("PRJ042_S33:full", 16, RATES)
    full[10:] = 0                                      # six whitelist barcodes without counts
    full[8:10] = 0
    full[8, 0] = 1                                     # two background barcodes of one count
    full[9, 6] = 1
    called = list(range(8))                            # the cells of GeneFull_Ex50pAS
    features = [(i, n, "Gene Expression") for i, n in GENES]
    gene = np.minimum(full, counts("PRJ042_S33:gene", 16, RATES))
    gene[10:] = 0
    write_mtx_folder(solo / "GeneFull_Ex50pAS" / "raw", raw_cells, features, full, gz=gz)
    write_mtx_folder(solo / "GeneFull_Ex50pAS" / "filtered", [raw_cells[i] for i in called], features, full[called], gz=gz)
    order = list(reversed(range(16)))
    gene_features = features
    gene_matrix = gene[order]
    if order_gene:
        swap = [1, 0] + list(range(2, len(features)))
        gene_features = [features[i] for i in swap]
        gene_matrix = gene_matrix[:, swap]
    write_mtx_folder(solo / "Gene" / "raw", [raw_cells[i] for i in order], gene_features, gene_matrix, gz=gz)
    gene_called = [0, 1, 2, 3, 9]                       # Gene's own cell filter: four cells and one background barcode
    gene_filtered = gene[gene_called][:, swap] if order_gene else gene[gene_called]
    write_mtx_folder(solo / "Gene" / "filtered", [raw_cells[i] for i in gene_called], gene_features, gene_filtered, gz=gz)
    velo = solo / "Velocyto" / "raw"
    velo.mkdir(parents=True)
    write_text(velo / ("barcodes.tsv" + ext), "".join(raw_cells[i] + "\n" for i in order))
    write_text(velo / ("features.tsv" + ext), "".join(f"{i}\t{n}\t{t}\n" for i, n, t in features))
    for k, layer in enumerate(("spliced", "unspliced", "ambiguous")):
        matrix = counts(f"PRJ042_S33:{layer}", 16, [1.5 - 0.4 * k] * len(features))
        matrix[10:] = 0
        write_text(velo / f"{layer}.mtx{ext}", mtx_text(matrix[order]))
    summary = [
        ("Number of Reads", "5000"), ("Reads With Valid Barcodes", valid), ("Sequencing Saturation", "0.25"),
        ("Q30 Bases in CB+UMI", "0.95"), ("Q30 Bases in RNA read", "0.93"),
        ("Reads Mapped to Genome: Unique+Multiple", "0.96"), ("Reads Mapped to Genome: Unique", "0.9"),
        ("Reads Mapped to GeneFull_Ex50pAS: Unique+Multiple GeneFull_Ex50pAS", "NoMulti"),
        ("Reads Mapped to GeneFull_Ex50pAS: Unique GeneFull_Ex50pAS", "0.8"),
        ("Estimated Number of Cells", "8"), ("UMIs in Cells", str(int(full[called].sum()))),
        ("Median UMI per Cell", str(int(np.median(full[called].sum(axis=1))))),
    ]
    write_text(solo / "GeneFull_Ex50pAS" / "Summary.csv", "".join(f"{k},{v}\n" for k, v in summary))


def solo_without_filtered(root, matrix, figures, counts_only=False):
    """A gzipped Solo.out as STAR 2.7.11b leaves it when it writes no filtered folder: raw/ of
    each feature and a Summary.csv with the given figures (reads, valid barcodes, saturation,
    Q30, mapped fractions, and the number of cells or None for a run without a cell filter). counts_only leaves
    Gene and Velocyto out."""
    solo = root / "Solo.out"
    names = barcodes("PRJ042_S35", len(matrix), suffix="")
    features = [(i, n, "Gene Expression") for i, n in GENES]
    write_mtx_folder(solo / "GeneFull_Ex50pAS" / "raw", names, features, matrix)
    if not counts_only:
        write_mtx_folder(solo / "Gene" / "raw", names, features, matrix)
        velo = solo / "Velocyto" / "raw"
        velo.mkdir(parents=True)
        write_text(velo / "barcodes.tsv.gz", "".join(b + "\n" for b in names))
        write_text(velo / "features.tsv.gz", "".join(f"{i}\t{n}\t{k}\n" for i, n, k in features))
        for layer in ("spliced", "unspliced", "ambiguous"):
            write_text(velo / f"{layer}.mtx.gz", mtx_text(matrix))
    reads, valid, saturation, quality, mapped, cells = figures
    summary = [
        ("Number of Reads", reads), ("Reads With Valid Barcodes", valid), ("Sequencing Saturation", saturation),
        ("Q30 Bases in CB+UMI", quality), ("Q30 Bases in RNA read", quality),
        ("Reads Mapped to Genome: Unique+Multiple", mapped), ("Reads Mapped to Genome: Unique", mapped),
        ("Reads Mapped to GeneFull_Ex50pAS: Unique+Multiple GeneFull_Ex50pAS", "NoMulti"),
        ("Reads Mapped to GeneFull_Ex50pAS: Unique GeneFull_Ex50pAS", "0" if valid == "0" else mapped),
    ]
    if cells is not None:
        summary += [
            ("Estimated Number of Cells", cells), ("Unique Reads in Cells Mapped to GeneFull_Ex50pAS", "0"),
            ("Fraction of Unique Reads in Cells", "-nan"), ("Mean Reads per Cell", "0"), ("UMIs in Cells", "0"),
        ]
    write_text(solo / "GeneFull_Ex50pAS" / "Summary.csv", "".join(f"{k},{v}\n" for k, v in summary))


def starsolo_cases():
    """The STARsolo outputs that decide between a failed and an empty capture."""
    out = HERE / "starsolo_cases"
    solo_out(out / "gzipped", gz=True)
    solo_out(out / "low_valid_barcodes", gz=True, valid="0.0847")
    background = counts("PRJ042_S35", 6, [0.2] * len(GENES))
    nothing = np.zeros((6, len(GENES)), dtype=np.int32)
    solo_without_filtered(out / "no_called_cells", background, ("5000", "0.97", "0.0102", "0.95", "0.9", "0"))
    # one figure is written nan, the others -nan: both forms occur
    solo_without_filtered(out / "no_reads", nothing, ("0", "nan", "-nan", "-nan", "-nan", "0"))
    solo_without_filtered(out / "wrong_whitelist", nothing, ("5000", "0", "-nan", "0.95", "0.9", "0"), counts_only=True)
    solo_without_filtered(out / "no_cell_filter", background, ("5000", "0.97", "0.0102", "0.95", "0.9", None), counts_only=True)


def placeholder_genes():
    """A gene table of the placeholder genes as the gene-table step writes it, without PHG0006
    and with PHG0099, which no matrix holds; PHG0002 under the symbol GENE2A, which no matrix
    writes; the transgene is exogenous."""
    out = HERE / "placeholder_genes"
    out.mkdir()
    lines = ["gene_id_versioned\tgene_id\tgene_symbol\tgene_type\tchromosome\tstart\tend\tstrand\tis_exogenous"]
    rows = [(i, "GENE2A" if i == "PHG0002" else n) for i, n in GENES if i != "PHG0006"] + [("PHG0099", "GENE99")]
    for k, (gene_id, symbol) in enumerate(rows):
        transgene = gene_id.startswith("PHTG")
        contig = "placeholder_transgene" if transgene else ("chrM" if symbol.startswith("MT-") else "chrP1")
        lines.append("\t".join([
            gene_id if transgene else f"{gene_id}.1", gene_id, symbol, "protein_coding", contig,
            str(100 * k + 1), str(100 * k + 80), "+", "true" if transgene else "false",
        ]))
    write_text(out / "genes.tsv", "\n".join(lines) + "\n")
    write_text(out / "exogenous_features.txt", "PHTG0001\n")


def main():
    for name in OWNED:
        target = HERE / name
        if target.is_dir():
            shutil.rmtree(target)
        elif target.exists():
            target.unlink()
    cells, genes = same_counts()
    h5ad_raw(cells, genes)
    velocity(cells, genes)
    no_called_cells()
    tables()
    solo_out(HERE / "starsolo_own_filtering")
    solo_out(HERE / "starsolo_gene_order", order_gene=True)
    starsolo_cases()
    placeholder_genes()


if __name__ == "__main__":
    main()
