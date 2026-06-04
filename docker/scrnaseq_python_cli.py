#!/usr/bin/env python3
"""TAFFISH scRNA-seq matrix-level helper CLIs."""

from __future__ import annotations

import argparse
import json
import math
import os
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

APP_NAME = "scrnaseq-python"
APP_VERSION = "0.1.0"
DEFAULT_MITO_PREFIXES = ("MT-", "mt-", "Mt-")


def parse_args() -> argparse.Namespace:
    prog = Path(sys.argv[0]).name
    dispatch = {
        "scrnaseq-python-import": build_import_parser,
        "scrnaseq-python-qc": build_qc_parser,
        "scrnaseq-python-filter": build_filter_parser,
        "scrnaseq-python-analysis": build_analysis_parser,
        "scrnaseq-python-marker": build_marker_parser,
        "scrnaseq-python-annotate": build_annotate_parser,
        "scrnaseq-python-summarize": build_summarize_parser,
        "scrnaseq-python-versions": build_versions_parser,
    }
    builder = dispatch.get(prog)
    if builder is None:
        parser = argparse.ArgumentParser(
            prog=prog,
            description="TAFFISH scRNA-seq helper toolkit.",
        )
        parser.add_argument(
            "command",
            choices=sorted(dispatch),
            help="helper command to run when invoked through the Python file",
        )
        ns, rest = parser.parse_known_args()
        sys.argv = [ns.command] + rest
        return parse_args()
    parser = builder()
    return parser.parse_args()


def build_import_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Import 10x matrix, 10x H5, or h5ad into the TAFFISH AnnData handoff format."
    )
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--matrix-dir", help="10x matrix directory")
    source.add_argument("--matrix-h5", help="10x filtered_feature_bc_matrix.h5")
    source.add_argument("--h5ad", help="input AnnData h5ad")
    p.add_argument("--metadata", help="optional cell metadata TSV with cell_barcode column")
    p.add_argument("--sample-id", default="sample", help="sample label used when metadata is absent")
    p.add_argument("--sample-key", default="sample", help="cell metadata sample column name")
    p.add_argument("--condition-key", default="condition", help="condition metadata column name")
    p.add_argument("--batch-key", default="batch", help="batch metadata column name")
    p.add_argument("--outdir", required=True, help="output directory")
    p.set_defaults(func=cmd_import)
    return p


def build_qc_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Compute cell and feature QC metrics and review plots.")
    p.add_argument("--h5ad", required=True, help="input h5ad")
    p.add_argument("--outdir", required=True, help="output directory")
    p.add_argument(
        "--mito-prefix",
        action="append",
        default=None,
        help="mitochondrial gene prefix; repeatable; default MT-, mt-, Mt-",
    )
    p.add_argument("--sample-key", default="sample", help="cell metadata sample column")
    p.set_defaults(func=cmd_qc)
    return p


def build_filter_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Apply explicit scRNA-seq QC filtering thresholds.")
    p.add_argument("--h5ad", required=True, help="input h5ad with QC metrics")
    p.add_argument("--outdir", required=True, help="output directory")
    p.add_argument("--config", help="optional run_config/config.used TSV")
    p.add_argument("--min-genes", type=int, help="minimum detected genes per retained cell")
    p.add_argument("--max-genes", type=int, help="maximum detected genes per retained cell")
    p.add_argument("--max-mito-pct", type=float, help="maximum mitochondrial percent")
    p.add_argument("--min-cells-per-gene", type=int, help="minimum detected cells per retained gene")
    p.add_argument("--sample-key", default="sample", help="cell metadata sample column")
    p.set_defaults(func=cmd_filter)
    return p


def build_analysis_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Run normalize/log1p/HVG/PCA/neighbors/UMAP/Leiden analysis.")
    p.add_argument("--h5ad", required=True, help="input filtered h5ad")
    p.add_argument("--outdir", required=True, help="output directory")
    p.add_argument("--n-top-genes", type=int, default=2000, help="number of HVGs")
    p.add_argument("--n-pcs", type=int, default=30, help="number of principal components")
    p.add_argument("--neighbors-k", type=int, default=15, help="number of neighbors")
    p.add_argument("--resolution", type=float, default=0.8, help="Leiden resolution")
    p.add_argument("--random-state", type=int, default=0, help="random seed")
    p.add_argument("--sample-key", default="sample", help="cell metadata sample column")
    p.add_argument("--condition-key", default="condition", help="cell metadata condition column")
    p.add_argument("--batch-key", default="batch", help="cell metadata batch column")
    p.add_argument("--hvg-flavor", default="seurat_v3", choices=["seurat_v3", "seurat"], help="HVG method")
    p.set_defaults(func=cmd_analysis)
    return p


def build_marker_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Rank marker genes for clusters in a processed h5ad.")
    p.add_argument("--h5ad", required=True, help="processed h5ad")
    p.add_argument("--outdir", required=True, help="output directory")
    p.add_argument("--cluster-key", default="cluster", help="cluster column in .obs")
    p.add_argument("--method", default="wilcoxon", choices=["wilcoxon", "t-test", "logreg"], help="Scanpy marker method")
    p.add_argument("--top-n", type=int, default=10, help="top markers per cluster for summaries and plots")
    p.set_defaults(func=cmd_marker)
    return p


def build_annotate_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Create candidate cluster annotations from labels or marker evidence.")
    p.add_argument("--h5ad", required=True, help="processed h5ad")
    p.add_argument("--outdir", required=True, help="output directory")
    p.add_argument("--markers", help="cluster_markers.tsv from scrnaseq-python-marker")
    p.add_argument("--marker-db", help="marker_genes.tsv with cell_type and gene columns")
    p.add_argument("--cluster-labels", help="manual labels TSV with cluster and cell_type columns")
    p.add_argument("--cluster-key", default="cluster", help="cluster column in .obs")
    p.set_defaults(func=cmd_annotate)
    return p


def build_summarize_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Export h5ad summary, cell metadata, and feature metadata.")
    p.add_argument("--h5ad", required=True, help="input h5ad")
    p.add_argument("--outdir", required=True, help="output directory")
    p.set_defaults(func=cmd_summarize)
    return p


def build_versions_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Print bundled scRNA-seq Python runtime versions.")
    p.add_argument("--tsv", action="store_true", help="print TSV only")
    p.set_defaults(func=cmd_versions)
    return p


def main() -> None:
    args = parse_args()
    args.func(args)


def mkdir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def read_h5ad(path: str) -> ad.AnnData:
    return sc.read_h5ad(path)


def ensure_unique_index(values: pd.Index, label: str) -> None:
    if values.has_duplicates:
        dupes = values[values.duplicated()].unique()[:5]
        raise SystemExit(f"{label} contains duplicate ids: {', '.join(map(str, dupes))}")


def read_table(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str).fillna("")


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    mkdir(path.parent)
    df.to_csv(path, sep="\t", index=False)


def matrix_nonzero(x: Any) -> int:
    if sparse.issparse(x):
        return int(x.nnz)
    return int(np.count_nonzero(np.asarray(x)))


def to_dense_2d(x: Any) -> np.ndarray:
    if sparse.issparse(x):
        return x.toarray()
    return np.asarray(x)


def first_existing_column(df: pd.DataFrame, names: list[str]) -> str | None:
    for name in names:
        if name in df.columns:
            return name
    return None


def component_versions() -> pd.DataFrame:
    import importlib.metadata as md

    names = [
        ("scrnaseq-python", APP_VERSION),
        ("python", platform.python_version()),
    ]
    for dist in [
        "scanpy",
        "anndata",
        "numpy",
        "scipy",
        "pandas",
        "h5py",
        "matplotlib",
        "seaborn",
        "scikit-learn",
        "statsmodels",
        "numba",
        "networkx",
        "pynndescent",
        "umap-learn",
        "igraph",
        "leidenalg",
        "scikit-misc",
    ]:
        try:
            version = md.version(dist)
        except md.PackageNotFoundError:
            version = "NA"
        names.append((dist, version))
    return pd.DataFrame(names, columns=["component", "version"])


def write_common_files(outdir: Path, command: str, params: dict[str, Any]) -> None:
    write_tsv(component_versions(), outdir / "versions.tsv")
    manifest = {
        "app": APP_NAME,
        "app_version": APP_VERSION,
        "command": command,
        "created_at": now_iso(),
        "parameters": {k: str(v) for k, v in sorted(params.items()) if k != "func"},
    }
    (outdir / "run.manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")


def write_plot_index(records: list[dict[str, str]], outdir: Path) -> None:
    if not records:
        return
    write_tsv(pd.DataFrame(records), outdir / "plot_index.tsv")


def save_current_figure(path_base: Path, title: str, records: list[dict[str, str]], kind: str) -> None:
    for suffix in ("png", "pdf"):
        path = path_base.with_suffix(f".{suffix}")
        mkdir(path.parent)
        plt.savefig(path, bbox_inches="tight", dpi=160)
        records.append({"plot_id": path_base.name, "kind": kind, "format": suffix, "path": str(path), "title": title})
    plt.close()


def add_basic_metadata(adata: ad.AnnData, sample_id: str, sample_key: str) -> None:
    if sample_key not in adata.obs.columns:
        adata.obs[sample_key] = sample_id
    adata.obs.index = adata.obs.index.astype(str)
    adata.var.index = adata.var.index.astype(str)
    ensure_unique_index(adata.obs_names, "cell barcodes")
    ensure_unique_index(adata.var_names, "feature names")


def attach_metadata(adata: ad.AnnData, metadata_path: str, sample_key: str) -> str:
    metadata = read_table(metadata_path)
    cell_col = first_existing_column(metadata, ["cell_barcode", "barcode", "cell", "cell_id"])
    if cell_col is None:
        raise SystemExit("metadata must contain cell_barcode, barcode, cell, or cell_id")
    if metadata[cell_col].duplicated().any():
        raise SystemExit("metadata contains duplicate cell barcodes")
    metadata = metadata.set_index(cell_col)
    common = adata.obs_names.intersection(metadata.index)
    if len(common) != adata.n_obs:
        missing = adata.obs_names.difference(metadata.index)[:5]
        raise SystemExit(f"metadata is missing {adata.n_obs - len(common)} cells, e.g. {', '.join(map(str, missing))}")
    for col in metadata.columns:
        adata.obs[col] = metadata.loc[adata.obs_names, col].astype(str).to_numpy()
    if sample_key not in adata.obs.columns:
        adata.obs[sample_key] = "sample"
    return "provided"


def cmd_import(args: argparse.Namespace) -> None:
    outdir = mkdir(Path(args.outdir))
    if args.matrix_dir:
        adata = sc.read_10x_mtx(args.matrix_dir, var_names="gene_symbols", make_unique=True)
        input_type = "matrix_dir"
        input_path = args.matrix_dir
    elif args.matrix_h5:
        adata = sc.read_10x_h5(args.matrix_h5)
        input_type = "matrix_h5"
        input_path = args.matrix_h5
    else:
        adata = read_h5ad(args.h5ad)
        input_type = "h5ad"
        input_path = args.h5ad

    add_basic_metadata(adata, args.sample_id, args.sample_key)
    metadata_source = "generated"
    if args.metadata:
        metadata_source = attach_metadata(adata, args.metadata, args.sample_key)

    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()
    adata.uns.setdefault("taffish_scrnaseq", {})
    adata.uns["taffish_scrnaseq"].update({"stage": "raw", "input_type": input_type})
    adata.write_h5ad(outdir / "adata.raw.h5ad")

    input_summary = pd.DataFrame(
        [
            ("input_type", input_type),
            ("input_path", input_path),
            ("n_cells", adata.n_obs),
            ("n_features", adata.n_vars),
            ("n_nonzero", matrix_nonzero(adata.X)),
            ("metadata_source", metadata_source),
        ],
        columns=["metric", "value"],
    )
    write_tsv(input_summary, outdir / "input_summary.tsv")
    write_tsv(adata.obs.reset_index(names="cell_barcode"), outdir / "cell_metadata.tsv")
    write_tsv(adata.var.reset_index(names="feature_id"), outdir / "feature_metadata.tsv")
    probe = pd.DataFrame(
        [
            ("n_cells", adata.n_obs),
            ("n_features", adata.n_vars),
            ("n_nonzero", matrix_nonzero(adata.X)),
            ("sparse", sparse.issparse(adata.X)),
        ],
        columns=["metric", "value"],
    )
    write_tsv(probe, outdir / "matrix_qc_probe.tsv")
    write_common_files(outdir, "scrnaseq-python-import", vars(args))


def ensure_qc_metrics(adata: ad.AnnData, prefixes: tuple[str, ...] = DEFAULT_MITO_PREFIXES) -> None:
    if "pct_counts_mitochondrial" in adata.obs and "n_cells_by_counts" in adata.var:
        return
    adata.var["mitochondrial"] = [str(name).startswith(prefixes) for name in adata.var_names]
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mitochondrial"], percent_top=None, log1p=False, inplace=True)


def cmd_qc(args: argparse.Namespace) -> None:
    outdir = mkdir(Path(args.outdir))
    plots = mkdir(outdir / "plots")
    plot_records: list[dict[str, str]] = []
    prefixes = tuple(args.mito_prefix or DEFAULT_MITO_PREFIXES)
    adata = read_h5ad(args.h5ad)
    ensure_qc_metrics(adata, prefixes)
    adata.uns.setdefault("taffish_scrnaseq", {})
    adata.uns["taffish_scrnaseq"].update({"stage": "qc", "mito_prefixes": list(prefixes)})
    adata.write_h5ad(outdir / "adata.qc.h5ad")

    cell_cols = ["total_counts", "n_genes_by_counts", "pct_counts_mitochondrial"]
    extra_cols = [c for c in [args.sample_key, "condition", "batch"] if c in adata.obs.columns]
    write_tsv(adata.obs.reset_index(names="cell_barcode")[["cell_barcode"] + extra_cols + cell_cols], outdir / "qc_metrics_cells.tsv")
    gene_cols = ["total_counts", "n_cells_by_counts", "mean_counts", "pct_dropout_by_counts", "mitochondrial"]
    write_tsv(adata.var.reset_index(names="feature_id")[["feature_id"] + [c for c in gene_cols if c in adata.var.columns]], outdir / "qc_metrics_genes.tsv")

    min_genes = max(1, min(200, int(math.floor(np.percentile(adata.obs["n_genes_by_counts"], 5)))))
    max_mito = max(5.0, min(20.0, float(math.ceil(np.percentile(adata.obs["pct_counts_mitochondrial"], 95)))))
    suggested = pd.DataFrame(
        [
            ("min_genes", min_genes, "suggested_threshold", "data-adaptive lower bound; review before filtering"),
            ("max_genes", "", "suggested_threshold", "empty means no upper threshold by default"),
            ("max_mito_pct", max_mito, "suggested_threshold", "data-adaptive upper bound; review before filtering"),
            ("min_cells_per_gene", 3, "default", "common minimal feature detection threshold"),
            ("n_pcs", 30, "default", "analysis default; reduce for tiny datasets"),
            ("neighbors_k", 15, "default", "analysis default; reduce for tiny datasets"),
            ("resolution", 0.8, "default", "Leiden clustering default"),
        ],
        columns=["parameter", "value", "source", "note"],
    )
    write_tsv(suggested, outdir / "suggested_thresholds.tsv")
    write_tsv(
        suggested.rename(columns={"source": "required"}).assign(
            required=lambda d: ["yes" if p in {"min_genes", "max_mito_pct", "min_cells_per_gene", "n_pcs", "neighbors_k", "resolution"} else "optional" for p in d["parameter"]]
        )[["parameter", "value", "required", "note"]],
        outdir / "run_config.template.tsv",
    )
    summary = pd.DataFrame(
        [
            ("n_cells", adata.n_obs),
            ("n_features", adata.n_vars),
            ("median_total_counts", float(np.median(adata.obs["total_counts"]))),
            ("median_detected_genes", float(np.median(adata.obs["n_genes_by_counts"]))),
            ("median_mito_pct", float(np.median(adata.obs["pct_counts_mitochondrial"]))),
        ],
        columns=["metric", "value"],
    )
    write_tsv(summary, outdir / "qc_summary.tsv")

    obs = adata.obs
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.2))
    axes[0].violinplot(obs["total_counts"], showmeans=True)
    axes[0].set_title("UMI counts")
    axes[1].violinplot(obs["n_genes_by_counts"], showmeans=True)
    axes[1].set_title("Detected genes")
    axes[2].violinplot(obs["pct_counts_mitochondrial"], showmeans=True)
    axes[2].set_title("Mito %")
    for ax in axes:
        ax.set_xticks([])
    save_current_figure(plots / "qc_violin", "QC violin", plot_records, "qc")

    plt.figure(figsize=(4.2, 3.5))
    plt.scatter(obs["total_counts"], obs["n_genes_by_counts"], c=obs["pct_counts_mitochondrial"], s=18)
    plt.xlabel("UMI counts")
    plt.ylabel("Detected genes")
    plt.colorbar(label="Mito %")
    save_current_figure(plots / "umi_gene_scatter", "UMI and gene scatter", plot_records, "qc")

    plt.figure(figsize=(4.2, 3.2))
    plt.hist(obs["pct_counts_mitochondrial"], bins=min(30, max(5, adata.n_obs // 2)))
    plt.xlabel("Mitochondrial percent")
    plt.ylabel("Cells")
    save_current_figure(plots / "mito_distribution", "Mitochondrial distribution", plot_records, "qc")

    if args.sample_key in obs.columns:
        sample_summary = obs.groupby(args.sample_key, observed=False).agg(
            cells=("total_counts", "size"),
            median_counts=("total_counts", "median"),
            median_genes=("n_genes_by_counts", "median"),
            median_mito_pct=("pct_counts_mitochondrial", "median"),
        )
    else:
        sample_summary = pd.DataFrame({"cells": [adata.n_obs], "median_counts": [obs["total_counts"].median()]}, index=["sample"])
    sample_summary.reset_index(names=args.sample_key).to_csv(outdir / "sample_qc_summary.tsv", sep="\t", index=False)
    sample_summary["cells"].plot(kind="bar", figsize=(4.5, 3.2))
    plt.ylabel("Cells")
    plt.xlabel(args.sample_key)
    save_current_figure(plots / "sample_qc_summary", "Sample QC summary", plot_records, "qc")

    write_plot_index(plot_records, outdir)
    write_common_files(outdir, "scrnaseq-python-qc", vars(args))


def read_config(path: str | None) -> dict[str, str]:
    if not path:
        return {}
    df = read_table(path)
    if "parameter" not in df.columns or "value" not in df.columns:
        raise SystemExit("config must contain parameter and value columns")
    return {str(row["parameter"]): str(row["value"]) for _, row in df.iterrows()}


def config_value(name: str, args: argparse.Namespace, cfg: dict[str, str], cast: Any, required: bool = True) -> Any:
    value = getattr(args, name.replace("-", "_"), None)
    if value is None:
        value = cfg.get(name, "")
    if value == "":
        if required:
            raise SystemExit(f"--{name} or config parameter {name} is required")
        return None
    return cast(value)


def cmd_filter(args: argparse.Namespace) -> None:
    outdir = mkdir(Path(args.outdir))
    plots = mkdir(outdir / "plots")
    plot_records: list[dict[str, str]] = []
    cfg = read_config(args.config)
    min_genes = config_value("min_genes", args, cfg, int)
    max_genes = config_value("max_genes", args, cfg, int, required=False)
    max_mito_pct = config_value("max_mito_pct", args, cfg, float)
    min_cells_per_gene = config_value("min_cells_per_gene", args, cfg, int)
    adata = read_h5ad(args.h5ad)
    ensure_qc_metrics(adata)

    reasons = []
    for _, row in adata.obs.iterrows():
        cell_reasons = []
        if row["n_genes_by_counts"] < min_genes:
            cell_reasons.append("min_genes")
        if max_genes is not None and row["n_genes_by_counts"] > max_genes:
            cell_reasons.append("max_genes")
        if row["pct_counts_mitochondrial"] > max_mito_pct:
            cell_reasons.append("max_mito_pct")
        reasons.append(";".join(cell_reasons) if cell_reasons else "retained")
    cell_keep = np.array([r == "retained" for r in reasons])
    filtered_cells = adata[cell_keep].copy()
    gene_detected = np.asarray((filtered_cells.X > 0).sum(axis=0)).ravel() if sparse.issparse(filtered_cells.X) else (filtered_cells.X > 0).sum(axis=0)
    gene_keep = gene_detected >= min_cells_per_gene
    result = filtered_cells[:, gene_keep].copy()
    result.uns.setdefault("taffish_scrnaseq", {})
    result.uns["taffish_scrnaseq"].update({"stage": "filtered"})
    result.write_h5ad(outdir / "adata.filtered.h5ad")

    obs_export = adata.obs.reset_index(names="cell_barcode")
    obs_export["filter_status"] = ["retained" if keep else "removed" for keep in cell_keep]
    obs_export["filter_reason"] = reasons
    write_tsv(obs_export[obs_export["filter_status"] == "retained"], outdir / "retained_cells.tsv")
    write_tsv(obs_export[obs_export["filter_status"] == "removed"], outdir / "removed_cells.tsv")
    var_export = adata.var.reset_index(names="feature_id")
    var_export["filter_status"] = ["retained" if keep else "removed" for keep in gene_keep]
    var_export["detected_cells_after_cell_filter"] = gene_detected
    write_tsv(var_export[var_export["filter_status"] == "retained"], outdir / "retained_features.tsv")
    write_tsv(var_export[var_export["filter_status"] == "removed"], outdir / "removed_features.tsv")

    config = pd.DataFrame(
        [
            ("min_genes", min_genes, "yes", "minimum detected genes per retained cell"),
            ("max_genes", "" if max_genes is None else max_genes, "optional", "maximum detected genes per retained cell"),
            ("max_mito_pct", max_mito_pct, "yes", "maximum mitochondrial percentage"),
            ("min_cells_per_gene", min_cells_per_gene, "yes", "minimum detected cells per retained feature"),
        ],
        columns=["parameter", "value", "required", "note"],
    )
    write_tsv(config, outdir / "config.used.tsv")
    decisions = pd.DataFrame(
        [
            ("min_genes", min_genes, "user_config" if args.config else "user_cli", "explicit filtering threshold"),
            ("max_genes", "" if max_genes is None else max_genes, "user_config" if args.config else "user_cli", "empty means no upper threshold"),
            ("max_mito_pct", max_mito_pct, "user_config" if args.config else "user_cli", "explicit filtering threshold"),
            ("min_cells_per_gene", min_cells_per_gene, "user_config" if args.config else "user_cli", "explicit filtering threshold"),
        ],
        columns=["decision", "value", "source", "note"],
    )
    write_tsv(decisions, outdir / "review_decisions.tsv")
    summary = pd.DataFrame(
        [
            ("cells_before", adata.n_obs),
            ("cells_after", result.n_obs),
            ("features_before", adata.n_vars),
            ("features_after", result.n_vars),
            ("cells_removed", int((~cell_keep).sum())),
            ("features_removed", int((~gene_keep).sum())),
        ],
        columns=["metric", "value"],
    )
    write_tsv(summary, outdir / "filter_summary.tsv")

    plt.figure(figsize=(4.5, 3.2))
    pd.Series({"before": adata.n_obs, "after": result.n_obs}).plot(kind="bar")
    plt.ylabel("Cells")
    save_current_figure(plots / "filter_before_after", "Filter before after", plot_records, "filter")
    write_plot_index(plot_records, outdir)
    write_common_files(outdir, "scrnaseq-python-filter", vars(args))


def cmd_analysis(args: argparse.Namespace) -> None:
    outdir = mkdir(Path(args.outdir))
    tables = mkdir(outdir / "tables")
    plots = mkdir(outdir / "plots")
    plot_records: list[dict[str, str]] = []
    adata = read_h5ad(args.h5ad)
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()

    n_top = max(1, min(args.n_top_genes, adata.n_vars))
    if args.hvg_flavor == "seurat_v3":
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat_v3", layer="counts")
    else:
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat")
        adata.X = adata.layers["counts"].copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata
    sc.pp.scale(adata, max_value=10, zero_center=False)
    n_comps = min(args.n_pcs, max(1, min(adata.n_obs, adata.n_vars) - 1))
    sc.tl.pca(adata, n_comps=n_comps, mask_var="highly_variable", svd_solver="arpack", random_state=args.random_state)
    k = min(args.neighbors_k, max(1, adata.n_obs - 1))
    sc.pp.neighbors(adata, n_neighbors=k, n_pcs=n_comps, random_state=args.random_state)
    sc.tl.umap(adata, random_state=args.random_state)
    sc.tl.leiden(adata, resolution=args.resolution, key_added="cluster", flavor="igraph", n_iterations=2, directed=False)
    adata.uns.setdefault("taffish_scrnaseq", {})
    adata.uns["taffish_scrnaseq"].update({"stage": "processed"})
    adata.write_h5ad(outdir / "adata.processed.h5ad")

    hvg = adata.var.reset_index(names="feature_id")
    write_tsv(hvg[["feature_id"] + [c for c in ["highly_variable", "means", "variances", "variances_norm"] if c in hvg.columns]], tables / "hvg.tsv")
    clusters = pd.DataFrame({"cell_barcode": adata.obs_names, "cluster": adata.obs["cluster"].astype(str).to_numpy()})
    for col in [args.sample_key, args.condition_key, args.batch_key]:
        if col in adata.obs.columns and col not in clusters.columns:
            clusters[col] = adata.obs[col].astype(str).to_numpy()
    write_tsv(clusters, tables / "clusters.tsv")
    group_cols = ["cluster"] + [c for c in [args.sample_key, args.condition_key, args.batch_key] if c in clusters.columns]
    comp = clusters.groupby(group_cols, dropna=False).size().reset_index(name="cells")
    write_tsv(comp, tables / "cluster_composition.tsv")
    emb = pd.DataFrame(adata.obsm["X_umap"], columns=["UMAP1", "UMAP2"])
    emb.insert(0, "cell_barcode", adata.obs_names)
    emb["cluster"] = adata.obs["cluster"].astype(str).to_numpy()
    write_tsv(emb, tables / "cell_embeddings_umap.tsv")
    variance = pd.DataFrame(
        {
            "pc": [f"PC{i + 1}" for i in range(len(adata.uns["pca"]["variance_ratio"]))],
            "variance_ratio": adata.uns["pca"]["variance_ratio"],
            "variance": adata.uns["pca"]["variance"],
        }
    )
    write_tsv(variance, tables / "pca_variance.tsv")
    write_tsv(
        pd.DataFrame(
            [
                ("target_sum", 10000),
                ("log1p", "true"),
                ("n_top_genes", n_top),
                ("n_pcs", n_comps),
                ("neighbors_k", k),
                ("resolution", args.resolution),
                ("cluster_method", "leiden"),
            ],
            columns=["metric", "value"],
        ),
        tables / "normalization_summary.tsv",
    )
    write_tsv(
        pd.DataFrame(
            [
                ("n_pcs", n_comps, "yes", "number of PCs used"),
                ("neighbors_k", k, "yes", "number of neighbors used"),
                ("resolution", args.resolution, "yes", "Leiden resolution"),
                ("hvg_flavor", args.hvg_flavor, "yes", "HVG method"),
            ],
            columns=["parameter", "value", "required", "note"],
        ),
        outdir / "config.used.tsv",
    )
    write_tsv(
        pd.DataFrame(
            [
                ("n_pcs", n_comps, "user_cli", "analysis setting"),
                ("neighbors_k", k, "user_cli", "analysis setting"),
                ("resolution", args.resolution, "user_cli", "candidate clustering setting"),
            ],
            columns=["decision", "value", "source", "note"],
        ),
        outdir / "review_decisions.tsv",
    )

    for color, name, title in [
        ("cluster", "umap_by_cluster", "UMAP by cluster"),
        (args.sample_key, "umap_by_sample", "UMAP by sample"),
        (args.condition_key, "umap_by_condition", "UMAP by condition"),
    ]:
        if color in adata.obs.columns:
            sc.pl.umap(adata, color=color, show=False)
            save_current_figure(plots / name, title, plot_records, "analysis")
    qc_colors = [c for c in ["total_counts", "n_genes_by_counts", "pct_counts_mitochondrial"] if c in adata.obs.columns]
    if qc_colors:
        sc.pl.umap(adata, color=qc_colors[:3], show=False)
        save_current_figure(plots / "umap_by_qc_metrics", "UMAP by QC metrics", plot_records, "analysis")
    plt.figure(figsize=(4.2, 3.2))
    plt.plot(range(1, len(variance) + 1), variance["variance_ratio"], marker="o")
    plt.xlabel("PC")
    plt.ylabel("Variance ratio")
    save_current_figure(plots / "pca_elbow", "PCA elbow", plot_records, "analysis")
    write_plot_index(plot_records, outdir)
    write_common_files(outdir, "scrnaseq-python-analysis", vars(args))


def expression_matrix_for_markers(adata: ad.AnnData) -> Any:
    if adata.raw is not None:
        return adata.raw.X, np.asarray(adata.raw.var_names)
    return adata.X, np.asarray(adata.var_names)


def pct_expressing(adata: ad.AnnData, cluster_key: str, gene: str, cluster: str) -> tuple[float, float]:
    x, names = expression_matrix_for_markers(adata)
    matches = np.where(names == gene)[0]
    if len(matches) == 0:
        return (float("nan"), float("nan"))
    col = int(matches[0])
    vec = x[:, col]
    if sparse.issparse(vec):
        vals = np.asarray(vec.toarray()).ravel()
    else:
        vals = np.asarray(vec).ravel()
    groups = adata.obs[cluster_key].astype(str).to_numpy()
    in_cluster = groups == str(cluster)
    pct_in = float((vals[in_cluster] > 0).mean() * 100) if in_cluster.any() else float("nan")
    pct_rest = float((vals[~in_cluster] > 0).mean() * 100) if (~in_cluster).any() else float("nan")
    return pct_in, pct_rest


def cmd_marker(args: argparse.Namespace) -> None:
    outdir = mkdir(Path(args.outdir))
    markers_dir = mkdir(outdir / "markers")
    plots = mkdir(outdir / "plots")
    plot_records: list[dict[str, str]] = []
    adata = read_h5ad(args.h5ad)
    if args.cluster_key not in adata.obs.columns:
        raise SystemExit(f"cluster key not found in h5ad: {args.cluster_key}")
    sc.tl.rank_genes_groups(adata, groupby=args.cluster_key, method=args.method)
    frames = []
    for cluster in adata.obs[args.cluster_key].astype(str).unique():
        df = sc.get.rank_genes_groups_df(adata, group=cluster)
        df = df.rename(columns={"names": "gene", "logfoldchanges": "log2fc", "pvals": "pvalue", "pvals_adj": "padj"})
        df.insert(0, "cluster", str(cluster))
        df["rank"] = np.arange(1, len(df) + 1)
        frames.append(df)
    markers = pd.concat(frames, ignore_index=True)
    rows = []
    for _, row in markers.iterrows():
        pct_in, pct_rest = pct_expressing(adata, args.cluster_key, str(row["gene"]), str(row["cluster"]))
        rows.append(
            {
                "cluster": row["cluster"],
                "gene": row["gene"],
                "score": row.get("scores", row.get("score", np.nan)),
                "log2fc": row.get("log2fc", np.nan),
                "pvalue": row.get("pvalue", np.nan),
                "padj": row.get("padj", np.nan),
                "pct_cluster": pct_in,
                "pct_rest": pct_rest,
                "rank": row["rank"],
            }
        )
    out = pd.DataFrame(rows)
    write_tsv(out, markers_dir / "cluster_markers.tsv")
    top = out.groupby("cluster", group_keys=False).head(args.top_n)
    write_tsv(top, markers_dir / "top_markers_per_cluster.tsv")
    summary = top.groupby("cluster").agg(top_genes=("gene", lambda x: ",".join(map(str, x))), n_markers=("gene", "size")).reset_index()
    write_tsv(summary, markers_dir / "marker_summary.tsv")

    top_genes = list(dict.fromkeys(top["gene"].astype(str).tolist()))[: max(1, args.top_n * len(summary))]
    if top_genes:
        sc.pl.dotplot(adata, var_names=top_genes, groupby=args.cluster_key, show=False)
        save_current_figure(plots / "marker_dotplot", "Marker dotplot", plot_records, "marker")
        matrix = []
        clusters = sorted(adata.obs[args.cluster_key].astype(str).unique())
        x, names = expression_matrix_for_markers(adata)
        dense = to_dense_2d(x)
        for cluster in clusters:
            mask = adata.obs[args.cluster_key].astype(str).to_numpy() == cluster
            values = []
            for gene in top_genes:
                match = np.where(names == gene)[0]
                values.append(float(np.mean(dense[mask, int(match[0])])) if len(match) else 0.0)
            matrix.append(values)
        plt.figure(figsize=(max(5, len(top_genes) * 0.35), max(3, len(clusters) * 0.35)))
        plt.imshow(np.asarray(matrix), aspect="auto", cmap="viridis")
        plt.xticks(range(len(top_genes)), top_genes, rotation=90)
        plt.yticks(range(len(clusters)), clusters)
        plt.colorbar(label="Mean expression")
        save_current_figure(plots / "marker_heatmap", "Marker heatmap", plot_records, "marker")
        panel = top.groupby("cluster").head(min(5, args.top_n)).copy()
        panel["label"] = panel["cluster"].astype(str) + ":" + panel["gene"].astype(str)
        plt.figure(figsize=(max(5, len(panel) * 0.35), 3.5))
        plt.bar(panel["label"], panel["score"].astype(float))
        plt.xticks(rotation=90)
        plt.ylabel("Score")
        save_current_figure(plots / "marker_rank_panel", "Marker rank panel", plot_records, "marker")
    write_plot_index(plot_records, outdir)
    write_common_files(outdir, "scrnaseq-python-marker", vars(args))


def load_marker_db(path: str) -> pd.DataFrame:
    df = read_table(path)
    cell_col = first_existing_column(df, ["cell_type", "candidate_cell_type", "label"])
    gene_col = first_existing_column(df, ["gene", "marker_gene", "gene_symbol"])
    if cell_col is None or gene_col is None:
        raise SystemExit("marker db must contain cell_type and gene columns")
    return df.rename(columns={cell_col: "cell_type", gene_col: "gene"})[["cell_type", "gene"]]


def cmd_annotate(args: argparse.Namespace) -> None:
    outdir = mkdir(Path(args.outdir))
    ann_dir = mkdir(outdir / "annotation")
    plots = mkdir(outdir / "plots")
    plot_records: list[dict[str, str]] = []
    adata = read_h5ad(args.h5ad)
    if args.cluster_key not in adata.obs.columns:
        raise SystemExit(f"cluster key not found in h5ad: {args.cluster_key}")
    clusters = sorted(adata.obs[args.cluster_key].astype(str).unique())
    annotations = []
    evidence_rows = []
    if args.cluster_labels:
        labels = read_table(args.cluster_labels)
        ccol = first_existing_column(labels, ["cluster", args.cluster_key])
        lcol = first_existing_column(labels, ["cell_type", "candidate_cell_type", "label"])
        if ccol is None or lcol is None:
            raise SystemExit("cluster labels must contain cluster and cell_type columns")
        mapping = {str(r[ccol]): str(r[lcol]) for _, r in labels.iterrows()}
        for cluster in clusters:
            label = mapping.get(cluster, "unknown")
            annotations.append(
                {
                    "cluster": cluster,
                    "candidate_cell_type": label,
                    "confidence": 1.0 if label != "unknown" else 0.0,
                    "method": "manual_label_table",
                    "evidence": "cluster_labels.tsv",
                    "status": "curated" if label != "unknown" else "unknown",
                    "note": "user-provided cluster label",
                }
            )
    elif args.marker_db and args.markers:
        db = load_marker_db(args.marker_db)
        markers = read_table(args.markers)
        if "cluster" not in markers.columns or "gene" not in markers.columns:
            raise SystemExit("markers table must contain cluster and gene columns")
        for cluster in clusters:
            top = set(markers[markers["cluster"].astype(str) == cluster].head(50)["gene"].astype(str))
            scores = []
            for cell_type, sub in db.groupby("cell_type"):
                genes = set(sub["gene"].astype(str))
                overlap = sorted(top & genes)
                if genes:
                    score = len(overlap) / len(genes)
                else:
                    score = 0.0
                scores.append((cell_type, score, overlap))
            scores.sort(key=lambda item: (-item[1], item[0]))
            best = scores[0] if scores else ("unknown", 0.0, [])
            status = "candidate" if best[1] > 0 else "unknown"
            annotations.append(
                {
                    "cluster": cluster,
                    "candidate_cell_type": best[0] if status == "candidate" else "unknown",
                    "confidence": round(float(best[1]), 4),
                    "method": "marker_overlap",
                    "evidence": ",".join(best[2]) if best[2] else "none",
                    "status": status,
                    "note": "candidate annotation; requires biological review",
                }
            )
            for cell_type, score, overlap in scores[:5]:
                evidence_rows.append(
                    {
                        "cluster": cluster,
                        "cell_type": cell_type,
                        "score": round(float(score), 4),
                        "overlap_genes": ",".join(overlap),
                    }
                )
    else:
        for cluster in clusters:
            annotations.append(
                {
                    "cluster": cluster,
                    "candidate_cell_type": "unknown",
                    "confidence": 0.0,
                    "method": "none",
                    "evidence": "none",
                    "status": "unknown",
                    "note": "no marker db or manual labels provided",
                }
            )
    ann = pd.DataFrame(annotations)
    write_tsv(ann, ann_dir / "cluster_annotation.tsv")
    mapping = dict(zip(ann["cluster"].astype(str), ann["candidate_cell_type"].astype(str)))
    adata.obs["candidate_cell_type"] = [mapping.get(str(c), "unknown") for c in adata.obs[args.cluster_key].astype(str)]
    cell_ann = pd.DataFrame(
        {
            "cell_barcode": adata.obs_names,
            "cluster": adata.obs[args.cluster_key].astype(str).to_numpy(),
            "candidate_cell_type": adata.obs["candidate_cell_type"].astype(str).to_numpy(),
        }
    )
    write_tsv(cell_ann, ann_dir / "cell_annotation.tsv")
    write_tsv(ann[["cluster", "candidate_cell_type", "confidence", "method", "status"]], ann_dir / "annotation_confidence.tsv")
    write_tsv(pd.DataFrame(evidence_rows) if evidence_rows else ann[["cluster", "evidence"]], ann_dir / "annotation_evidence.tsv")
    adata.uns.setdefault("taffish_scrnaseq", {})
    adata.uns["taffish_scrnaseq"].update({"stage": "annotated"})
    adata.write_h5ad(outdir / "adata.annotated.h5ad")
    if "X_umap" in adata.obsm:
        sc.pl.umap(adata, color="candidate_cell_type", show=False)
        save_current_figure(plots / "umap_by_cell_type", "UMAP by candidate cell type", plot_records, "annotation")
    plt.figure(figsize=(4.5, 3.2))
    plt.bar(ann["cluster"].astype(str), ann["confidence"].astype(float))
    plt.xlabel("Cluster")
    plt.ylabel("Confidence")
    save_current_figure(plots / "annotation_confidence", "Annotation confidence", plot_records, "annotation")
    if evidence_rows:
        ev = pd.DataFrame(evidence_rows)
        pivot = ev.pivot(index="cluster", columns="cell_type", values="score").fillna(0)
        plt.figure(figsize=(max(4, pivot.shape[1] * 0.5), max(3, pivot.shape[0] * 0.4)))
        plt.imshow(pivot.to_numpy(), aspect="auto", cmap="magma")
        plt.xticks(range(pivot.shape[1]), pivot.columns, rotation=90)
        plt.yticks(range(pivot.shape[0]), pivot.index)
        plt.colorbar(label="Marker overlap score")
        save_current_figure(plots / "marker_evidence_dotplot", "Marker evidence dotplot", plot_records, "annotation")
    write_plot_index(plot_records, outdir)
    write_common_files(outdir, "scrnaseq-python-annotate", vars(args))


def cmd_summarize(args: argparse.Namespace) -> None:
    outdir = mkdir(Path(args.outdir))
    adata = read_h5ad(args.h5ad)
    write_tsv(
        pd.DataFrame(
            [
                ("n_cells", adata.n_obs),
                ("n_features", adata.n_vars),
                ("n_nonzero", matrix_nonzero(adata.X)),
                ("has_raw", adata.raw is not None),
                ("obs_columns", ",".join(map(str, adata.obs.columns))),
                ("var_columns", ",".join(map(str, adata.var.columns))),
            ],
            columns=["metric", "value"],
        ),
        outdir / "h5ad_summary.tsv",
    )
    write_tsv(adata.obs.reset_index(names="cell_barcode"), outdir / "cell_metadata.tsv")
    write_tsv(adata.var.reset_index(names="feature_id"), outdir / "feature_metadata.tsv")
    write_common_files(outdir, "scrnaseq-python-summarize", vars(args))


def cmd_versions(args: argparse.Namespace) -> None:
    df = component_versions()
    if args.tsv:
        print(df.to_csv(sep="\t", index=False), end="")
    else:
        for _, row in df.iterrows():
            print(f"{row['component']}\t{row['version']}")


if __name__ == "__main__":
    main()
