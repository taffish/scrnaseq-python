# Single-cell RNA-seq in Python

Import single-cell RNA-seq matrices into AnnData and use separate Python tools for quality control, filtering and analysis.

> If you use TAFFISH in your research, please [cite the TAFFISH paper](https://doi.org/10.1093/bioinformatics/btag825).

**TAFFISH Tool** · `scrnaseq-python` · `0.1.0-r1` · [TAFFISH Hub](https://taffish.github.io/en/apps/scrnaseq-python/0.1.0-r1/)

**[Installation](#installation) · [Quick Start](#quick-start) · [Usage](#usage) · [Inputs and Outputs](#inputs-and-outputs) · [Technical Details](#technical-details) · [Citation](#license-and-citation)**

## Installation

New to TAFFISH? [Install TAFFISH](https://github.com/taffish/taffish-docs/blob/main/en/quick-start.en.md#install-taffish) and prepare a supported container backend first.

Container platforms: `linux/amd64`, `linux/arm64`.

```sh
taf update
taf install scrnaseq-python 0.1.0-r1
```

## Quick Start

Place `matrix.mtx.gz`, `barcodes.tsv.gz` and `features.tsv.gz` or `genes.tsv.gz` in `filtered_feature_bc_matrix/`. Provide `cells.tsv` with a matching `cell_barcode` column and use a fresh, writable `import-results/` directory.

```sh
taf-scrnaseq-python-v0.1.0-r1 scrnaseq-python-import \
  --matrix-dir filtered_feature_bc_matrix \
  --metadata cells.tsv \
  --sample-id sample1 \
  --outdir import-results
```

Check `import-results/input_summary.tsv` and `import-results/cell_metadata.tsv`. The imported AnnData object is `import-results/adata.raw.h5ad`.

## Usage

Use `scrnaseq-python-import` to load the matrix and `scrnaseq-python-qc` to review cell and feature metrics before choosing filters.

### Included Runtime

The image extends `taf-scanpy` and therefore includes Python 3.12, Scanpy
1.12.1, AnnData, NumPy, SciPy, pandas, h5py, matplotlib, seaborn,
scikit-learn, statsmodels, numba, networkx, UMAP/pynndescent, igraph,
leidenalg, and scikit-misc. The helper commands add a TAFFISH-maintained
matrix-level interface on top of that runtime.

Print bundled versions:

```sh
taf-scrnaseq-python scrnaseq-python-versions
```

The r1 dependency set is deliberately conservative. It covers the helper
features implemented here: 10x matrix/H5/h5ad I/O, QC metrics, explicit
filtering, normalization, HVG selection including Seurat v3 flavor, PCA,
neighbors, UMAP, Leiden clustering, marker ranking, marker-overlap candidate
annotation, TSV/JSON output, and static plots.

The container does not install `bbknn`, `harmonypy`, `scanorama`, `scrublet`,
`celltypist`, `scvi-tools`, or legacy `louvain`. Those packages correspond to
larger optional analysis decisions: batch integration, doublet detection,
reference/model-driven annotation, deep generative modeling, or legacy
clustering. They should be added later only when a flow explicitly needs that
method and the resource, model, license, and smoke boundaries are clear.

### Helper Commands

Because `command_mode = true`, call helper commands explicitly:

```sh
taf-scrnaseq-python scrnaseq-python-import --help
taf-scrnaseq-python scrnaseq-python-qc --help
taf-scrnaseq-python scrnaseq-python-filter --help
taf-scrnaseq-python scrnaseq-python-analysis --help
taf-scrnaseq-python scrnaseq-python-marker --help
taf-scrnaseq-python scrnaseq-python-annotate --help
taf-scrnaseq-python scrnaseq-python-summarize --help
```

The default command is Python, so custom scripts can run in the same pinned
runtime:

```sh
taf-scrnaseq-python python analysis.py
```

### QC

`scrnaseq-python-qc` calculates per-cell and per-feature QC metrics and writes
review plots plus suggested thresholds. Suggested thresholds are advisory only;
downstream flows must not silently treat them as final user decisions.

```sh
taf-scrnaseq-python scrnaseq-python-qc \
  --h5ad import-results/adata.raw.h5ad \
  --outdir qc-results
```

Main outputs:

```text
qc-results/
  adata.qc.h5ad
  qc_metrics_cells.tsv
  qc_metrics_genes.tsv
  suggested_thresholds.tsv
  run_config.template.tsv
  qc_summary.tsv
  sample_qc_summary.tsv
  plots/
    qc_violin.png
    qc_violin.pdf
    umi_gene_scatter.png
    umi_gene_scatter.pdf
    mito_distribution.png
    mito_distribution.pdf
    sample_qc_summary.png
    sample_qc_summary.pdf
```

### Filtering

Filtering requires explicit thresholds either as CLI options or a config TSV.
This is intentional: QC threshold selection is a review point in scRNA-seq.

```sh
taf-scrnaseq-python scrnaseq-python-filter \
  --h5ad qc-results/adata.qc.h5ad \
  --min-genes 200 \
  --max-mito-pct 10 \
  --min-cells-per-gene 3 \
  --outdir filter-results
```

Main outputs:

```text
filter-results/
  adata.filtered.h5ad
  config.used.tsv
  review_decisions.tsv
  filter_summary.tsv
  retained_cells.tsv
  removed_cells.tsv
  retained_features.tsv
  removed_features.tsv
  plots/filter_before_after.png
  plots/filter_before_after.pdf
```

### Analysis

`scrnaseq-python-analysis` runs a conservative Scanpy-style analysis route:
highly variable genes, normalize total, log1p, scale, PCA, neighbors, UMAP, and
Leiden clustering.

```sh
taf-scrnaseq-python scrnaseq-python-analysis \
  --h5ad filter-results/adata.filtered.h5ad \
  --n-top-genes 2000 \
  --n-pcs 30 \
  --neighbors-k 15 \
  --resolution 0.8 \
  --outdir analysis-results
```

Main outputs:

```text
analysis-results/
  adata.processed.h5ad
  config.used.tsv
  review_decisions.tsv
  tables/
    hvg.tsv
    clusters.tsv
    cluster_composition.tsv
    cell_embeddings_umap.tsv
    pca_variance.tsv
    normalization_summary.tsv
  plots/
    umap_by_cluster.png
    umap_by_sample.png
    umap_by_condition.png
    umap_by_qc_metrics.png
    pca_elbow.png
```

Leiden is the supported r1 clustering method. Louvain is not included in r1.

### Markers

`scrnaseq-python-marker` ranks markers per cluster and writes a flow-facing TSV
with stable column names:

```sh
taf-scrnaseq-python scrnaseq-python-marker \
  --h5ad analysis-results/adata.processed.h5ad \
  --cluster-key cluster \
  --top-n 10 \
  --outdir marker-results
```

Main outputs:

```text
marker-results/
  markers/
    cluster_markers.tsv
    top_markers_per_cluster.tsv
    marker_summary.tsv
  plots/
    marker_dotplot.png
    marker_heatmap.png
    marker_rank_panel.png
```

`cluster_markers.tsv` uses:

```text
cluster	gene	score	log2fc	pvalue	padj	pct_cluster	pct_rest	rank
```

### Candidate Annotation

`scrnaseq-python-annotate` provides only basic candidate annotation support. It
can use a user-supplied marker database or a manual cluster label table.

Marker database format:

```text
cell_type	gene
T cell	CD3D
B cell	MS4A1
```

Manual labels format:

```text
cluster	cell_type
0	T cell
1	B cell
```

Example:

```sh
taf-scrnaseq-python scrnaseq-python-annotate \
  --h5ad analysis-results/adata.processed.h5ad \
  --markers marker-results/markers/cluster_markers.tsv \
  --marker-db marker_genes.tsv \
  --outdir annotation-results
```

Main outputs:

```text
annotation-results/
  adata.annotated.h5ad
  annotation/
    cluster_annotation.tsv
    cell_annotation.tsv
    annotation_confidence.tsv
    annotation_evidence.tsv
  plots/
    umap_by_cell_type.png
    annotation_confidence.png
    marker_evidence_dotplot.png
```

Unless users provide a curated label table, annotation status is `candidate` or
`unknown`. The tool does not claim final manual cell type curation.

### TAFFISH help

```sh
taf-scrnaseq-python-v0.1.0-r1 --help
```

See [this release on TAFFISH Hub](https://taffish.github.io/en/apps/scrnaseq-python/0.1.0-r1/) for the original help and, where available, structured guides, parameters and command previews.

## Inputs and Outputs

### Supported Inputs

`scrnaseq-python-import` supports:

- 10x matrix directory containing `matrix.mtx.gz`, `features.tsv.gz` or
  `genes.tsv.gz`, and `barcodes.tsv.gz`
- 10x HDF5 feature-barcode matrix
- existing AnnData `.h5ad`
- optional cell metadata TSV with a `cell_barcode`, `barcode`, `cell`, or
  `cell_id` column

Example:

```sh
taf-scrnaseq-python scrnaseq-python-import \
  --matrix-dir filtered_feature_bc_matrix \
  --metadata cells.tsv \
  --sample-id sample1 \
  --outdir import-results
```

Main outputs:

```text
import-results/
  adata.raw.h5ad
  input_summary.tsv
  cell_metadata.tsv
  feature_metadata.tsv
  matrix_qc_probe.tsv
  versions.tsv
  run.manifest.json
```

## Technical Details

Release: [v0.1.0-r1](https://github.com/taffish/scrnaseq-python/tree/v0.1.0-r1) · [Package manifest](https://github.com/taffish/scrnaseq-python/blob/8587b40d8f95919199db54fe70e562f47be1d5ac/taffish.toml) · Image: `ghcr.io/taffish/scrnaseq-python:0.1.0-r1`

<details>
<summary>Package overview</summary>

`taf-scrnaseq-python` is a TAFFISH first-party Python runtime and helper toolkit
for matrix-level single-cell RNA-seq workflows. It is designed for downstream
`scrnaseq-*` flows that need stable AnnData `h5ad` handoff files, reviewable QC
tables, filtering records, Scanpy analysis outputs, marker summaries, candidate
annotations, and static plots.

It is not a one-command black-box scRNA-seq workflow. The flow layer remains
responsible for project directories, step logs, provenance, report assembly, and
review checkpoints. This tool provides reusable, versioned helper commands.

</details>

<details>
<summary>Package Identity</summary>

- name: `scrnaseq-python`
- command: `taf-scrnaseq-python`
- kind: `tool`
- TAFFISH version: `0.1.0-r1`
- container image: `ghcr.io/taffish/scrnaseq-python:0.1.0-r1`
- default command: `python`
- upstream type: TAFFISH first-party runtime
- base runtime: `ghcr.io/taffish/scanpy:1.12.1-r1`
- package/helper license: Apache-2.0
- Scanpy upstream license: BSD-3-Clause

</details>

<details>
<summary>Boundaries</summary>

r1 deliberately does not perform FASTQ-to-matrix quantification, Cell Ranger
wrapping, genome reference/index building, doublet detection, batch integration,
reference/model-driven annotation, atlas download, marker database download,
GPU/RAPIDS analysis, scATAC, multiome, CITE-seq, spatial transcriptomics,
V(D)J/TCR/BCR analysis, or final biological interpretation.

Use future dedicated apps or flows for CellTypist, SingleR, Scrublet,
Harmony/BBKNN/Scanorama, scVI/scvi-tools, FASTQ quantification, and reference
preparation.

</details>

<details>
<summary>Smoke Coverage</summary>

Smoke tests check:

- helper commands and version reporting are available
- Scanpy 1.12.1 and key Python packages import
- h5ad import and summary export work
- a tiny synthetic 10x matrix runs through import, QC, filtering, analysis,
  marker ranking, candidate annotation, and summary
- key H5AD, TSV, PNG/PDF, version, and manifest outputs are created

Each smoke test creates its own `/tmp/taf-scrnaseq-python-*` workspace and does
not require network access, reference data, atlas files, marker databases, or
models.

</details>

## License and Citation

TAFFISH packaging: `Apache-2.0`.

Upstream license information: Apache-2.0.

### Citation

For the Scanpy analysis runtime, cite:

Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression
data analysis. Genome Biology 19, 15 (2018). DOI: 10.1186/s13059-017-1382-0.

### Citing TAFFISH

Han K et al. [TAFFISH: shell-native command-level reproducibility for bioinformatics](https://doi.org/10.1093/bioinformatics/btag825). *Bioinformatics*. 2026;42(12):btag825.
