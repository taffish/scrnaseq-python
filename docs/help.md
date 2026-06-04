scrnaseq-python 0.1.0-r1

TAFFISH first-party Python helper runtime for matrix-level single-cell
RNA-seq workflows. It provides stable helper commands for 10x/h5ad import,
QC metrics, explicit filtering, Scanpy analysis, marker ranking, candidate
annotation, tables, plots, and AnnData h5ad handoff.

This is not a one-command black-box scRNA-seq workflow. Flow apps should use
these helpers for computation, while the flow layer handles output directory
layout, step logs, provenance, report assembly, and review checkpoints.

TAFFISH wrapper usage:
  taf-scrnaseq-python --help
  taf-scrnaseq-python --version
  taf-scrnaseq-python -- --version
  taf-scrnaseq-python python analysis.py
  taf-scrnaseq-python scrnaseq-python-versions

Helper commands:
  scrnaseq-python-import
      Import 10x matrix directory, 10x H5, or h5ad to adata.raw.h5ad.

  scrnaseq-python-qc
      Compute per-cell and per-feature QC metrics, QC plots, and suggested
      thresholds. Suggestions are not final filtering decisions.

  scrnaseq-python-filter
      Apply explicit min_genes, max_genes, max_mito_pct, and
      min_cells_per_gene thresholds. Writes retained/removed tables and
      review_decisions.tsv.

  scrnaseq-python-analysis
      Run normalize total, log1p, HVG, scale, PCA, neighbors, UMAP, and
      Leiden clustering. Writes processed h5ad, cluster tables, UMAP
      coordinates, and plots.

  scrnaseq-python-marker
      Rank cluster markers and write cluster_markers.tsv,
      top_markers_per_cluster.tsv, marker_summary.tsv, and marker plots.

  scrnaseq-python-annotate
      Create candidate cluster annotation from marker_genes.tsv or
      cluster_labels.tsv. Default status is candidate or unknown unless a
      user-provided curated label table is supplied.

  scrnaseq-python-summarize
      Export h5ad summary, cell metadata, feature metadata, versions.tsv,
      and run.manifest.json.

  scrnaseq-python-versions
      Print bundled component versions.

Examples:
  taf-scrnaseq-python scrnaseq-python-import \
    --matrix-dir filtered_feature_bc_matrix \
    --metadata cells.tsv \
    --sample-id sample1 \
    --outdir import-results

  taf-scrnaseq-python scrnaseq-python-qc \
    --h5ad import-results/adata.raw.h5ad \
    --outdir qc-results

  taf-scrnaseq-python scrnaseq-python-filter \
    --h5ad qc-results/adata.qc.h5ad \
    --min-genes 200 \
    --max-mito-pct 10 \
    --min-cells-per-gene 3 \
    --outdir filter-results

  taf-scrnaseq-python scrnaseq-python-analysis \
    --h5ad filter-results/adata.filtered.h5ad \
    --n-top-genes 2000 \
    --n-pcs 30 \
    --neighbors-k 15 \
    --resolution 0.8 \
    --outdir analysis-results

  taf-scrnaseq-python scrnaseq-python-marker \
    --h5ad analysis-results/adata.processed.h5ad \
    --cluster-key cluster \
    --top-n 10 \
    --outdir marker-results

  taf-scrnaseq-python scrnaseq-python-annotate \
    --h5ad analysis-results/adata.processed.h5ad \
    --markers marker-results/markers/cluster_markers.tsv \
    --marker-db marker_genes.tsv \
    --outdir annotation-results

Supported inputs:
  - 10x matrix directory with matrix.mtx.gz, features.tsv.gz or genes.tsv.gz,
    and barcodes.tsv.gz
  - 10x filtered_feature_bc_matrix.h5
  - AnnData .h5ad
  - optional cell metadata TSV with cell_barcode, barcode, cell, or cell_id

Main outputs:
  import:     adata.raw.h5ad, input_summary.tsv, cell_metadata.tsv,
              feature_metadata.tsv, matrix_qc_probe.tsv
  qc:         adata.qc.h5ad, qc_metrics_cells.tsv,
              qc_metrics_genes.tsv, suggested_thresholds.tsv,
              run_config.template.tsv, QC plots
  filter:     adata.filtered.h5ad, config.used.tsv,
              review_decisions.tsv, retained/removed tables
  analysis:   adata.processed.h5ad, hvg.tsv, clusters.tsv,
              cluster_composition.tsv, cell_embeddings_umap.tsv,
              pca_variance.tsv, UMAP/PCA plots
  marker:     cluster_markers.tsv, top_markers_per_cluster.tsv,
              marker_summary.tsv, marker plots
  annotation: adata.annotated.h5ad, cluster_annotation.tsv,
              cell_annotation.tsv, annotation_confidence.tsv,
              annotation_evidence.tsv, annotation plots

Included runtime:
  Python 3.12, Scanpy 1.12.1, AnnData, NumPy, SciPy, pandas, h5py,
  matplotlib, seaborn, scikit-learn, statsmodels, numba, networkx,
  UMAP/pynndescent, igraph, leidenalg, and scikit-misc. The image extends
  ghcr.io/taffish/scanpy:1.12.1-r1.

Dependency boundary:
  r1 dependencies cover the implemented helper features: 10x matrix/H5/h5ad
  I/O, QC metrics, explicit filtering, normalization, HVG selection including
  Seurat v3 flavor, PCA, neighbors, UMAP, Leiden clustering, marker ranking,
  marker-overlap candidate annotation, TSV/JSON output, and static plots.

  bbknn, harmonypy, scanorama, scrublet, celltypist, scvi-tools, and legacy
  louvain are not installed in r1. They belong to optional future method lines:
  batch integration, doublet detection, reference/model-driven annotation,
  deep generative modeling, or legacy clustering.

Boundaries:
  r1 does not perform FASTQ-to-matrix quantification, Cell Ranger wrapping,
  genome reference/index building, doublet detection, batch integration,
  reference/model-driven annotation, atlas download, marker database download,
  GPU/RAPIDS analysis, scATAC, multiome, CITE-seq, spatial transcriptomics,
  V(D)J/TCR/BCR analysis, or final biological interpretation.

  Leiden clustering is supported in r1. Louvain is not included in r1.

  Suggested QC thresholds and candidate annotations are review aids. They are
  not final biological decisions.

Citation:
  Wolf, Angerer, and Theis. SCANPY: large-scale single-cell gene expression
  data analysis. Genome Biology 19, 15 (2018). DOI: 10.1186/s13059-017-1382-0.
