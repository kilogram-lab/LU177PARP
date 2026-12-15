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

## Follow-up analyses

Run lineage.py, chromosomes.py, signals.py, robustness.py, repair2.py and overview.py in this order after the first analysis. Derived outputs live under 03result/round2. The chromosome analysis downloads the public UCSC mm39 ncbiRefSeq table and caches it locally. Check SHA256 against 6ee9230280a3f9f0c4f4a9be718bcfff840053cb1ef54656bb1f29e532632017 for identical positions. The plots compare expression by genomic region and do not call DNA copy numbers.

N0 and N1 are provisional granulocyte states. The classifier measures similarity to internally defined N1 versus C5, with the opposite library used for training. No external lineage truth is assumed. Marker gates and blind reclustering assess sensitivity. Sources are shares of captured UMIs. Paired RNA detection alone does not measure communication. Repair estimates use shared stratum weights equal to the smaller group count, requiring at least five cells on each side. The reported n for matched summaries is the sum of weights.

## Lcn2 and unified figure edition

Run lcn2.py and stroma.py after the follow-up analyses. Both read local matrices and annotations. The Lcn2 panel separates library contribution, detection, expression, non-Lcn2 depth matching and sensitivity gates. Subclusters are exploratory and numbered within their respective parent. Candidate receptors are not functional evidence.

For a full redraw from existing analysis objects, run the following Python scripts in sequence.

    plots.py atlas.py focus.py states.py lineage.py signals.py overview.py
    chromosomes.py repair2.py sensitivity.py lcn2.py stroma.py verify_figures.py

theme.py defines the ordered figure list, the white-background [ggsci NPG-inspired palette](https://nanx.me/ggsci/articles/ggsci.html), neutral extensions for mixed labels, and the shared PDF and 350 dpi PNG exports. The current figure edition is in 03result/Figures_NPG. Verification checks filenames, page boundaries, labels, proportions and image density. It writes a bookmarked PDF atlas and manifest in 03result/LCN2.

## Focused manuscript figures

Run python manuscript.py after the full workflow. It reconstructs panel scores from normalized counts, cross-checks both weighting schemes, calculates leave-one-gene-out contrasts, and exports two figures and nine CSV tables under 04output. T1 to T5 contain the main numeric results. S1 to S4 contain the gene panels, marker data, stratum weights and omission diagnostics. No compound was tested in these libraries. Group differences are descriptive.

### Final v1 tumor branch (07–10)

After final_annotation.py, run tumor_v1.py, tumor_screen.py, then tumor_figures.py with Python from this folder.
Keep console versions and all outputs locally in 03result/tumor_v1. The screen downloads mouse MSigDB 2025.1 and KEGG mmu if missing. Retain the local input files for exact reproduction because KEGG is live. See sources.csv for checksums. Scores are descriptive weighted running sums without inference. The seven state descriptions in the renderer refer to this fixed dataset and seed.

For within-state Figures 09 and 10 run state_contrasts.py, state_pathways.py and state_figures.py in order after the tumor branch. These verify the archived sources and write to 03result/tumor_v1/by_state. Balanced contrasts use shared weights by state, cycle proxy and depth. No inferential tests are performed.

New Figure 09 (independent of old expression contrasts): after Figures 07–08 and the archived mouse GMT download, run screen09.py then plot09.py. Outputs stay under 03result/tumor_v1/figure09. IRDS core uses three mouse counterparts from PMID 19001271 for descriptive purposes only.

Figures 10 and 11: after screen09.py, run focus_states.py then plot_focus_states.py. This branch requires the archived sources.csv and local gene sets from tumor_screen.py. The four within-state contrasts, descriptive GSEA, overlap tables and plots are saved locally in 03result/tumor_v1/figure10_11.

Figures 12 and 13: after focus_states.py run s1_joint.py then plot_s1_joint.py. Run s1_null.py for the supplemental Figure 11B competitive gene-set statistics (not a condition test). Results stay in 03result/tumor_v1/figure12_13.

## Manuscript figures
Run `python paper_figures.py` after the atlas, tumor_v1, screen09, focus_states, s1_joint and s1_null workflows and their plots. Requires PyMuPDF and Pillow in addition to the analysis environment. The script checks state counts, rebuilds three main figures and copies a fixed list of supplementary figures and aggregate tables into the local 04output folder. Supplement IDs S01 to S17 are independent of source plot IDs. The index records SHA-256 checksums. No manuscript, data or rendered figures are committed.

Figure 2B uses descriptive state names. S17 verifies S1 marker means and repeats representation and cycling summaries without C0/C6, keeping original state assignments fixed. See 07_named_states, 07_marker_means and 07_S1_sensitivity in the local tables folder.
