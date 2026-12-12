# LU177PARP

Exploratory mouse tumor single-cell RNA analysis. Public code only. No sample data are distributed.

Use Python 3.12 with requirements.txt and R 4.6 with Matrix and SeuratObject for optional RDS verification. Place this checkout in 02script alongside local 01data and an empty 03result. The pipeline expects two vendor folders 01data/<group>/<group> for control and Lu177, with 2.Basic_analysis, 3.Seurat and 6.CellTypeAnno subfolders. Scripts overwrite named derived files on rerun. Preserve audit logs locally.

Run from this directory in order.

1. python audit.py checks raw, called and doublet-filtered matrices, IDs and metadata. Review zero differences before analysis.
2. python vendor.py checks vendor CPM against retained-feature totals. Rscript check.R checks RDS counts.
3. python cluster.py applies QC, saves normalized data, PCA, labels and shared UMAP. python plots.py generates QC and PCA plots.
4. python inspect_markers.py reviews lineages. python subset.py computes subset partitions.
5. python atlas.py applies dataset-specific curated cluster mappings. Verify marker identities before applying these mappings to a rerun. Cluster numbers may change across software environments.
6. python focus.py, python sensitivity.py and python states.py generate descriptive analyses, sensitivity tables and figure checks.

Seed 177. Called barcodes are matched back to raw counts. Minimum 500 UMI and 300 genes, maximum 10% mitochondrial, vendor singlets only. Library-size normalization to 10000 and log1p. Standardized dispersion in 20 mean bins, 2500 features, z scaling clipped at 10. No regression or batch integration. PCA 50, first 30 for symmetric 20-NN graph and UMAP. Leiden resolution 0.6 with 0.35 and 1.0 comparisons. Subsets use 1500 dispersed genes, 20 PCs, 15 neighbors and resolution 0.5. Marker ranks are differences of mean log expression. No cell-level treatment tests. One library per condition, independent animal count unresolved.

Tumor-like and immune assignments are provisional. Signature values are unweighted mean log expression. S-like and G2M-like are exploratory proxies. Paired transcripts do not establish signaling. Low-count droplets provide a background diagnostic only. No treatment inference, functional repair claims or absolute infiltration estimates.
