#!/usr/bin/env python3
"""Offline functional smoke for taf-scrnaseq-python."""

from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np
from scipy import io, sparse


def run(cmd: list[str]) -> None:
    subprocess.run(cmd, check=True)


def require(path: Path) -> None:
    if not path.exists() or path.stat().st_size == 0:
        raise SystemExit(f"missing or empty output: {path}")


def write_gzip(path: Path, text: str) -> None:
    with gzip.open(path, "wt") as handle:
        handle.write(text)


def make_10x_matrix(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(17)
    cells = 36
    genes = 42
    x = rng.poisson(1.2, size=(cells, genes)).astype(np.int32)
    groups = np.repeat([0, 1, 2], cells // 3)
    for i, group in enumerate(groups):
        start = group * 6
        x[i, start : start + 6] += rng.poisson(3.0, size=6)
    x[:, 0] += rng.poisson(1.0, size=cells)
    matrix = sparse.coo_matrix(x.T)
    with gzip.open(path / "matrix.mtx.gz", "wb") as handle:
        io.mmwrite(handle, matrix)
    features = []
    for i in range(genes):
        name = "MT-Gene00" if i == 0 else f"Gene{i:02d}"
        features.append(f"ENSG{i:05d}\t{name}\tGene Expression\n")
    write_gzip(path / "features.tsv.gz", "".join(features))
    write_gzip(path / "barcodes.tsv.gz", "".join(f"cell{i:03d}-1\n" for i in range(cells)))


def make_10x_h5(path: Path) -> None:
    rng = np.random.default_rng(23)
    cells = 12
    genes = 10
    x = rng.poisson(1.0, size=(cells, genes)).astype(np.int32)
    x[:, 0:3] += rng.poisson(2.0, size=(cells, 3))
    matrix = sparse.csc_matrix(x.T)
    with h5py.File(path, "w") as handle:
        group = handle.create_group("matrix")
        group.create_dataset("data", data=matrix.data.astype(np.int32))
        group.create_dataset("indices", data=matrix.indices.astype(np.int64))
        group.create_dataset("indptr", data=matrix.indptr.astype(np.int64))
        group.create_dataset("shape", data=np.asarray(matrix.shape, dtype=np.int64))
        group.create_dataset("barcodes", data=np.asarray([f"h5cell{i:03d}-1".encode() for i in range(cells)]))
        features = group.create_group("features")
        features.create_dataset("id", data=np.asarray([f"ENSGH5{i:05d}".encode() for i in range(genes)]))
        features.create_dataset("name", data=np.asarray([("MT-H5Gene00" if i == 0 else f"H5Gene{i:02d}").encode() for i in range(genes)]))
        features.create_dataset("feature_type", data=np.asarray([b"Gene Expression"] * genes))
        features.create_dataset("genome", data=np.asarray([b"test"] * genes))
        features.create_dataset("_all_tag_keys", data=np.asarray([b"genome"]))


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("usage: scrnaseq_python_smoke.py OUTDIR")
    root = Path(sys.argv[1])
    matrix_dir = root / "matrix"
    matrix_h5 = root / "matrix.h5"
    make_10x_matrix(matrix_dir)
    make_10x_h5(matrix_h5)

    metadata = root / "cells.tsv"
    metadata.write_text(
        "cell_barcode\tsample\tcondition\tbatch\n"
        + "".join(
            f"cell{i:03d}-1\tS1\t{'treated' if i >= 18 else 'control'}\tB{1 + (i % 2)}\n"
            for i in range(36)
        )
    )
    marker_db = root / "marker_genes.tsv"
    marker_db.write_text(
        "cell_type\tgene\n"
        "TypeA\tGene01\nTypeA\tGene02\nTypeA\tGene03\n"
        "TypeB\tGene07\nTypeB\tGene08\nTypeB\tGene09\n"
        "TypeC\tGene13\nTypeC\tGene14\nTypeC\tGene15\n"
    )

    imported = root / "import"
    imported_h5 = root / "import_h5"
    qc = root / "qc"
    filt = root / "filter"
    analysis = root / "analysis"
    marker = root / "marker"
    annot = root / "annotation"
    summary = root / "summary"

    run(["scrnaseq-python-import", "--matrix-dir", str(matrix_dir), "--metadata", str(metadata), "--outdir", str(imported)])
    require(imported / "adata.raw.h5ad")
    require(imported / "input_summary.tsv")
    run(["scrnaseq-python-import", "--matrix-h5", str(matrix_h5), "--sample-id", "h5sample", "--outdir", str(imported_h5)])
    require(imported_h5 / "adata.raw.h5ad")
    require(imported_h5 / "input_summary.tsv")
    run(["scrnaseq-python-qc", "--h5ad", str(imported / "adata.raw.h5ad"), "--outdir", str(qc)])
    require(qc / "adata.qc.h5ad")
    require(qc / "plots" / "qc_violin.png")
    run(
        [
            "scrnaseq-python-filter",
            "--h5ad",
            str(qc / "adata.qc.h5ad"),
            "--outdir",
            str(filt),
            "--min-genes",
            "1",
            "--max-mito-pct",
            "100",
            "--min-cells-per-gene",
            "1",
        ]
    )
    require(filt / "adata.filtered.h5ad")
    require(filt / "config.used.tsv")
    run(
        [
            "scrnaseq-python-analysis",
            "--h5ad",
            str(filt / "adata.filtered.h5ad"),
            "--outdir",
            str(analysis),
            "--n-top-genes",
            "20",
            "--n-pcs",
            "8",
            "--neighbors-k",
            "6",
            "--resolution",
            "0.5",
        ]
    )
    require(analysis / "adata.processed.h5ad")
    require(analysis / "tables" / "clusters.tsv")
    require(analysis / "plots" / "umap_by_cluster.png")
    run(["scrnaseq-python-marker", "--h5ad", str(analysis / "adata.processed.h5ad"), "--outdir", str(marker), "--top-n", "5"])
    require(marker / "markers" / "cluster_markers.tsv")
    require(marker / "plots" / "marker_dotplot.png")
    run(
        [
            "scrnaseq-python-annotate",
            "--h5ad",
            str(analysis / "adata.processed.h5ad"),
            "--markers",
            str(marker / "markers" / "cluster_markers.tsv"),
            "--marker-db",
            str(marker_db),
            "--outdir",
            str(annot),
        ]
    )
    require(annot / "adata.annotated.h5ad")
    require(annot / "annotation" / "cluster_annotation.tsv")
    run(["scrnaseq-python-summarize", "--h5ad", str(annot / "adata.annotated.h5ad"), "--outdir", str(summary)])
    require(summary / "h5ad_summary.tsv")
    require(summary / "versions.tsv")
    print("scrnaseq-python smoke ok")


if __name__ == "__main__":
    main()
