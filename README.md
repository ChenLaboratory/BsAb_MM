# Bispecific antibody therapy in multiple myeloma

This repository contains the code to reproduce the analysis in the following
unpublished manuscript:<br>
<br>
**In situ visualization of multiple myeloma bone marrow microenvironments during bispecific antibody therapy**<br>
<br>
Jeremy Er<sup>1,2,3,&#36;,&#42;</sup>, Ruqian Lyu<sup>1,2,&#36;</sup>, Raymond K.H. Yip<sup>1,2</sup>, Amanda Light<sup>1,2</sup>, Joel Rimes<sup>1,2</sup>, Georgia K. Atkin-Smith<sup>1,2</sup>, Nicole Saw<sup>2,4</sup>, Dominik Schienstock<sup>5</sup>, Scott Mueller<sup>2,6</sup>, Emma C. Watson<sup>1</sup>, Pradeep Rajasekhar<sup>1</sup>, Kelly Rogers<sup>1,2</sup>, Ellen Tsui<sup>1</sup>, Mark Dowling<sup>2,3,7</sup>, Ian A. Parish<sup>2,4</sup>, Simon Harrison<sup>3,7</sup>, Yunshun Chen<sup>1,2,#,&#42;</sup> and Edwin D. Hawkins<sup>1,2,#,&#42;</sup><br>
<br>
<sup>&#36;</sup>These authors contributed equally.
<sup>#</sup>These authors jointly supervised this work.
<sup>&#42;</sup>Corresponding authors.

# Data and scripts

29 Xenium bone sections (BCMA, KLH and non-transplant (NT) cohorts; four batches), re-segmented with proseg 2.0.5. This folder starts from the processed objects, so the figures can be redrawn without the raw Xenium data. Sections 01 and 02 rebuild those objects from the raw run and need data that is not included.

```
data/                      processed objects and input tables (described below)
scripts/
  01_resegmentation_proseg_xeniumranger/   raw transcripts -> proseg segmentation -> Xenium Ranger
  02_joint_clustering_filtering/           join the samples, QC filter, cluster
  03_ROI_identification_scider/            plasma-gene ROIs; cell counts per hex bin
  04_hexbin/                               40 µm hex expression objects, niche clustering, niche maps
  05_R_analysis/                           DEGs, composition and density tests, manuscript panels
software_versions.md       R, Python and tool versions
```

---

## Getting the data

The processed objects and input tables in `data/` are not stored in this repository. They are deposited on Zenodo: [10.5281/zenodo.24449881](https://doi.org/10.5281/zenodo.24449881).

The record is one archive, `mm2025_data.tar.gz` (8.3 GB; about 19 GB unpacked, 100 files). Download it and extract it in the root of this repository, so that `data/` sits next to `scripts/`:

```bash
git clone https://github.com/ChenLaboratory/BsAb_MM.git
cd BsAb_MM
tar -xzf /path/to/mm2025_data.tar.gz
```
---

## Sample and cohort naming

The four non-transplant control sections were called `WT_*` (cohort `ROSA_WT`) in the raw-data folders and in the working files. In this package they are renamed **NT** (non-transplant), and the cohort labels follow the time points. The new names are used in every table, object, script and figure here.

| Field | Name in this package | Earlier name(s) |
|---|---|---|
| Sample (`SampleName`, `sample_id`) | `NT_35`, `NT_37RF`, `NT_41`, `NT_42` | `WT_35`, `WT_37RF`, `WT_41`, `WT_42` |
| Cell ID | `NT_41_Cell<code>-1` | `WT_41_Cell<code>-1` |
| Cohort | `NT` | `ROSA_WT` |
| Cohort | `Day_3_KLH`, `Day_3_BCMA` | unchanged |
| Cohort | `Day_6_KLH`, `Day_6_BCMA` | `Day_7_KLH`, `Day_7_BCMA` |
| Cohort | `Day_24_KLH`, `Day_24_BCMA` | `4_doses_*` (sample sheet), `Day_28_*` (analysis scripts) |
| Group (`Sample_Meta.txt`) | `BCMA`, `KLH`, `NT` | `WT` for the control sections |

`data/sample_rename_map.csv` holds this mapping. `BatchFolder` and `XeniumFolder` in `Sample_Meta.txt` are the names of the raw Xenium run folders and keep their original wording (for example `ROSA-WT-41_RF`, `7daysBCMA_120_RF`); read the `SampleName` of the same row to match a folder to a section here. Folders written by the workflows (`proseg_<sample>/`, `hex_sbj_<sample>/`) are named after `SampleName`, so they use the new names when the workflow is run again. One text field inside `all_cells_raw_counts_annotated.h5ad`, `uns['provenance']['based_on']`, names an unshipped notebook whose file name still says `WT`; it was left as written.

---

## Running the scripts

```bash
module load R/4.5.2 proj gdal geos        # proj, gdal and geos are needed to load sf (03 hex Rmd, Fig5/2026-08-27_fig5h.R)
                                          # also ImageMagick/7.1.1 for scripts that call sciderHex::plotGrid
export R_LIBS_USER=/path/to/r-library     # packages and versions: software_versions.md
cd /path/to/this/folder
Rscript scripts/05_R_analysis/ms_figures/Fig3/pb_degs_heatmaps.R
```

- **Data root.** R scripts use `MM_ROOT` if it is set. Otherwise they use the nearest parent of the working directory that contains `data/Sample_Meta.txt`, so they run from anywhere inside this folder. The workflow files (`.smk`, `.py`) need `MM_ROOT` exported.
- **Library path.** Most R scripts start with `.libPaths("…/renvs/")`, the author's library. On another machine delete that line. `.libPaths(path)` replaces `R_LIBS_USER` instead of adding to it, so leaving the line in hides your own library. The two Rmd files in `03_celltype_composition_tests/` and `04_celltype_densities_CD8T_stroma/`, and their helper `20251218_quasi_binomial_cell_type_proportion.R`, have no such line and use `R_LIBS_USER`.
- **Outputs.** Scripts write to `figures/` (created on first run) and, for the heavy re-runs in 03 and 04, to `output/`. Neither folder is part of this package. Shipped inputs are never overwritten.
- **Rmd files** are run with knitr (no pandoc needed). knitr carries on after a chunk error unless `error = FALSE` is set, so keep it in. Replace the path and name:

  ```bash
  Rscript -e 'knitr::opts_chunk$set(error = FALSE, fig.path = "figures/html/fig/"); knitr::knit("scripts/<folder>/<file>.Rmd", output = "figures/html/<name>.md")'
  ```
- **Workflow files.** Paths inside the `.smk` and `.py` files for their own inputs and outputs (`../output/…`, `../code/…`) keep the original working layout: the workflow was run from a folder next to `output/`, with the scripts in a sibling `code/`. Adjust them to your layout.

### External inputs (not shipped)

Only the steps that rebuild processed objects need these. Export the variables before running.

| Variable | Used by | Points to |
|---|---|---|
| `MM_ROOT` | `.smk`, `.py` in 01, 02, 04 | this folder (they read `data/Sample_Meta.txt`) |
| `XENIUM_DATA_DIR` | 01 | raw Xenium runs: `<dir>/<BatchFolder>/<XeniumFolder>/transcripts.parquet` |
| `PROSEG_BIN`, `PROSEG_TO_BAYSOR_BIN`, `XENIUMRANGER_BIN` | 01 | the proseg 2.0.5, `proseg-to-baysor` and Xenium Ranger 4.0 executables |
| `PROSEG_XENIUM_DIR` | 03 (`29_`, `30_`), 04 | Xenium Ranger output: `<dir>/proseg_<sample>/outs/` |
| `ALL_CELLS_OBS_CSV` | 03 (`29_`, `30_`) | obs table of the joined, filtered, clustered AnnData (`…_filtered_clustered_meta_added.obs.csv`) |
| `HEX_SPE_ROOT` | 04, `05_R_analysis/02_hexbin_clustering` | per-sample hex objects: `<dir>/hex_sbj_<sample>/<sample>_hex_grid40expr_obj.rds` |
| `SINGULARITY_CACHE_DIR` | `Fig4/dynverse_slingshot.R` | cache for the dyno container images |

### Inputs for scripts

Every script reads shipped files from `data/`. The scripts below also read a file that another script wrote under `figures/`, so the writer must run first:

| Script | Reads from `figures/` | Written by |
|---|---|---|
| `ms_figures/Fig3/pb_degs_heatmaps.R`, `ms_figures/Fig5/Fig5_b_selected_stroma_genes_bulk_degs.R` | `20260422_out/whole_sample/heatmap_data/heatmap_data_all_contrasts.rds` | `01_whole_bone_pseudobulk_DEGs/2026-04-22_Whole_Sample_PB_DEG.Rmd` |
| `ms_figures/Fig4/20260828_cd8t_boxplots.R` | `2026_08_28_outs/*.csv` | `04_celltype_densities_CD8T_stroma/2026-08-28_quasi_bin_fig_cd8_broad_types.Rmd` |
| `ms_figures/Fig5/cell_densities_tme_vs_nontme.R`, `ms_figures/Fig5/cd8_subtypes_densities_tme_vs_nontme.R` | `2026-08-28_hexbin_based_cell_counts_sample_roi_groups/*.data.csv` | `03_ROI_identification_scider/2026-08-28_hexbin_based_cell_counts_sample_roi_groups.Rmd` |
| `ms_figures/Fig5/2026-08-27_fig5h_adding_tests_simply.R` | `manuscript/fig5_h_excl4_13_aug2026.csv` | `ms_figures/Fig5/2026-08-27_fig5h.R` |

`Fig5/2026-08-27_fig5h.R` reads the shipped `data/04_scider_ROI/cell_annotation_roi_hex.csv`, so it does not wait for the 03 Rmd.

---

## Data

### `data/01_all_cells/`: all cells and whole-bone pseudobulk

| File | Notes |
|---|---|
| `all_cells_raw_counts_annotated.h5ad` | All cells. Raw integer counts in `X` (475 genes), `obsm['X_umap']`, `obsm['spatial']`, and multi-level labels: `annot_broad` plus `annot_{B,MonoMacDC,T,Cd4,Cd8,Plasma,Stromal}_refined`. A refined label is a cell kept in that lineage; `Excluded_*` is in the lineage but dropped from the refined analysis; NaN is not in that lineage. |
| `cell_annotation_no_T_contaminants.csv` | One row per cell: the cells of the h5ad minus 17,005 T-lineage contaminants, with the cell-type labels the scripts use. First of the two [per-cell tables](#per-cell-tables). |
| `pb_alljoin_4batches_proseg_xenium_filtered_clustered_meta_added.counts.csv` | Whole-bone pseudobulk counts: samples × genes (one row per section, labelled `<Cohort>_<SampleName>`, one column per gene). |
| `pb_…meta_added.obs.csv` | Sample sheet for that pseudobulk (`Cohort`, `SampleName`). |
| `pb_…meta_added.var.csv` | Gene table for the pseudobulk. |

### `data/02_lineages/`: re-clustered lineages

The `.csv` label files are what the scripts read (CD4, CD8 and stromal labels). The `.h5ad` files are the processed objects behind them; no shipped script reads them.

| File | Notes |
|---|---|
| `B_cells/b_cells_reclustered.h5ad` | B-cell re-clustering (`b_cells_leiden0.5` and labels). |
| `Mono_DC_Mac/mo_dc_mac_reclustered_1209.h5ad` | Monocyte / DC / macrophage re-clustering (`mo_dc_mac_cells_leiden0.1_labels`). |
| `T_cells/20260114_t_cells_update.h5ad` | T and NK cells (`draft_annot_t_cells_leiden1`). |
| `CD4T_cells/cd4_t_cells_annt.h5ad` | CD4 T re-clustering. |
| `CD4T_cells/cd4_t_cells_annt.obs.csv` | CD4 labels (`cd4_t_cells_annt_leiden0.3_annot`), including Foxp3-negative and Foxp3-positive. |
| `CD8T_cells/20251106_cd8t_cells.h5ad` | CD8 T re-clustering (`cd8t_cells_leiden1`). |
| `CD8T_cells/cd8t_cells_reclustered_excl2_9.obs.csv` | Final CD8 state labels used in the figures (clusters 2 and 9 excluded). |
| `Stromal_cells/20251104_stromal_cells.h5ad` | Stromal re-clustering (`stromal_cells_leiden1`). |
| `Stromal_cells/20260511_stroma_types_fixed_msc_plasma.csv` | Final stromal subtype labels after the MSC–plasma fix. Cells labelled `Invalid_MSC` are dropped by the scripts. |
| `MSC_plasma_cells/2026-04-15_msc_plasma.h5ad` | MSC–plasma sub-clustering (`msc_plasma_leiden0.3`). |
| `MSC_plasma_cells/2026-04-15_msc_plasma.obs.csv` | MSC–plasma cell labels. |
| `Plasma_cells/fig4_plasma_recluster.h5ad` | Plasma re-clustering used for the manuscript (August 2026; cluster 10 removed). |

### `data/03_hexbin_clustering/`: 40 µm hex niches

| File | Notes |
|---|---|
| `hex_sbj_merged_hex_grid40expr_obj_clustered.qs2` | All samples' 40 µm hex bins, merged and clustered with Seurat (qs2). |
| `…_meta.rds` | Hex metadata: coordinates, sample, Seurat cluster. |
| `…_colors.rds` | Named color vector for the niche clusters. |
| `…_markers.csv` | Positive markers per niche (`FindAllMarkers`). |

### `data/04_scider_ROI/`: plasma-gene density ROIs

ROIs are high-density regions of Sdc1 + Jchain + Prdm1 on a 40 µm grid (column `jchain_prdm1_sdc1_roi`). BCMA_120LF and the four NT sections have no per-sample files: no grid passed the density cutoff.

| File | Notes |
|---|---|
| `20260828_plasma_gene_roi_selected_params_v3.csv` | Chosen `grid_length_x`, `ngrid_min` and `min_density` per sample. |
| `per_sample/<sample>/<sample>_spe_roi.rds` | SpatialExperiment with the ROI call for that section. |
| `per_sample/<sample>/<sample>_roi_assign.csv` | Per-cell ROI assignment. |
| `per_sample/<sample>/<sample>_selected_params.csv` | Cutoffs applied to that section. |
| `cell_annotation_roi_hex.csv` | Per-cell table with final cell type, plasma-gene ROI and hex region. See [Per-cell tables](#per-cell-tables). |

### Other tables in `data/`

| File | Notes |
|---|---|
| `Sample_Meta.txt` | Sample sheet for the 29 analysed sections: group, cohort, bone, sample name, batch, Xenium folder. The original sheet also listed BCMA_251 and BCMA_320; they are not analysed and were removed (the join script also excludes BCMA_255). Space-separated. Names follow [Sample and cohort naming](#sample-and-cohort-naming); the two folder columns keep the raw-data wording. |
| `sample_rename_map.csv` | Old → new names for samples, cohorts and group (see [Sample and cohort naming](#sample-and-cohort-naming)). |
| `grand_color_table.csv` | Hex colors for cell-type and cohort labels (`label_name`, `hex_code`, `label_type`). |
| `all_samples.isBM.assigned.hex.csv` | Each 40 µm hex bin labeled bone marrow (`BM`) or not (`None_BM`), with coordinates and niche cluster. The file marks niches 4, 6, 9 and 10 as `None_BM`; the scripts then reset niche 4 to `BM`. |
| `20251124_cd8t_cells_add_labels_add_raw_counts.rds` | CD8 T Seurat object (raw counts and state labels) used for the pseudotime figure. |

### Per-cell tables

Two tables hold one row per cell. They are two stages of the same annotation and both are required.

| | `data/01_all_cells/cell_annotation_no_T_contaminants.csv` | `data/04_scider_ROI/cell_annotation_roi_hex.csv` |
|---|---|---|
| Cells | 5,488,049 | 5,462,811 |
| What it is | Starting cell annotation: the 5,505,054 cells of `all_cells_raw_counts_annotated.h5ad` minus 17,005 T-lineage contaminants (cells with stromal or myeloid signal: CD8 clusters 2 and 9, and the `Tcells_Mix_stroma` and `Tcells_Mix_myeloid` clusters). B cells and monocyte / DC / macrophage labels are refined. Not built by any script in this package. | Output of the 03 hex Rmd: the starting table after the corrections below. Rebuilt from the first table, and shipped so the Fig5 script does not depend on that run. |
| Read by | the 03 hex Rmd, the composition Rmd (`03_celltype_composition_tests`) and the CD8 Rmd (`04_celltype_densities_CD8T_stroma`) | `ms_figures/Fig5/2026-08-27_fig5h.R` |

The first table cannot be replaced by the second. The composition and CD8 Rmd files apply their own label corrections and use the `Cd8_High` label, which the second table no longer has.

The 03 hex Rmd turns the first table into the second:

- Removes the 25,238 cells labelled `Invalid_MSC` in the stromal label file.
- Updates `corrected_tier1_t_tier2`: splits CD4 into `Cd4_Foxp3_Neg` / `Cd4_Foxp3_Pos`, applies the stromal subtypes, and replaces the 117,304 `Cd8_High` cells with six CD8 subtypes (`Naive_like`, `Early_activated`, `Trans_prolif.`, `Trans_eff.`, `Stem_like`, `Terminally_differentiated`).
- Replaces the old Plasma+T ROI with the plasma-gene ROI from `per_sample/*_roi_assign.csv`.
- Adds the hex columns.

Re-running the Rmd writes `cell_annotation_roi_hex.csv` to `figures/2026-08-28_hexbin_based_cell_counts_sample_roi_groups/`. It is byte-identical to the shipped copy (checked on a re-run in this folder).

| Column | In | Meaning |
|---|---|---|
| `cell_id` | both | Cell ID, `<sample>_Cell<id>-1`. Unique. |
| `sample_id`, `SampleName` | both | Section name, for example `BCMA_109LT`. |
| `SampleNameJoin` | both | `<Cohort>_<sample>` (`NT_NT_35` for an NT section). Not read by the scripts. |
| `Cohort` | both | `NT`, `Day_3_*`, `Day_6_*`, `Day_24_*`, where `*` = `BCMA` or `KLH`. |
| `x_centroid`, `y_centroid` | both | Cell centroid in the section, µm. |
| `corrected_tier1_t_tier2` | both | Cell-type label used by the scripts. See above for how the second table differs. |
| `roi` | both | In the first table: superseded Plasma+T ROI id. In the second: plasma-gene ROI id; empty = outside any ROI. In the four full-myeloma sections (BCMA_366, KLH_367, KLH_373, KLH_376) leftover non-ROI cells are folded into the dominant ROI. |
| `transcript_counts`, `cell_area` | both | From the proseg segmentation. Not read by the scripts. |
| `leiden1.2`, `draft_annot_leiden1.2`, `cell_type_lv1`, `cell_type_lv2`, `draft_tier1_annot`, `corrected_tier1_annot` | both | Intermediate annotation levels kept for traceability. Not read by the scripts. |
| `V1` / unnamed first column | both | Row index. |
| `old_plasma_t_roi` | second | Superseded Plasma+T ROI string, `<sample>-ROI_<id>`. Not read by the scripts. |
| `sample_id_roi` | second | Plasma-gene ROI string, `<sample>-ROI_<roi>`. |
| `is_BM` | second | `BM` if the nearest 40 µm hex bin is bone marrow (niche 4 counted as BM), otherwise `None_BM`. |
| `nearest_hex_node` | second | Node id of that nearest hex bin, for example `180-39`. |

---

## Scripts

### 01 Re-segmentation: `scripts/01_resegmentation_proseg_xeniumranger/`

Builds the cell segmentation from raw Xenium transcripts, which are not in this folder. Needs `MM_ROOT`, `XENIUM_DATA_DIR` and the tool variables listed above.

| Script | Input | Output |
|---|---|---|
| `01a_run_proseg2.0.5.smk` | Each sample's `transcripts.parquet` (path from `Sample_Meta.txt` under `XENIUM_DATA_DIR`) | proseg 2.0.5 segmentation for the main batches |
| `01b_run_proseg205_batch32.smk` | Same, for the extra batch-32 sections (NT_37RF, BCMA_368LH) | proseg output for those sections |
| `02_lift_to_xenium.smk` | proseg segmentation | `proseg-to-baysor`, then `xeniumranger import-segmentation` |

### 02 Joint clustering and filtering: `scripts/02_joint_clustering_filtering/`

Turns the Xenium Ranger outputs into one filtered, clustered AnnData. The joined object is not in this folder; the lineage objects in `data/02_lineages/` and the annotated all-cell file are the processed results. Needs `MM_ROOT`; runs in the Python environment listed in `software_versions.md` (GPU).

| Script | Input | Output |
|---|---|---|
| `run_integrate_4batches_by_proseg_xenium.smk` | Paths to the join and leiden scripts and the Ranger outputs | Runs the two Python steps below |
| `join4batches_anndata_proseg_xenium.py` | Per-sample Xenium Ranger outputs listed in `data/Sample_Meta.txt` (excludes BCMA_320, BCMA_251, BCMA_255) | One joined AnnData |
| `run_leiden_allsamples.py` | `argv[1]` input `.h5ad`, `argv[2]` output path. Uses rapids-singlecell on GPU | QC-filtered object: normalised data, PCA, neighbours, Leiden/Louvain, UMAP |

### 03 Plasma-gene ROIs: `scripts/03_ROI_identification_scider/`

Finds ROIs from Sdc1 + Jchain + Prdm1 density and joins them to cell type and hex region. The selected ROI files are already in `data/04_scider_ROI/`. Re-running the sweep needs `PROSEG_XENIUM_DIR` and `ALL_CELLS_OBS_CSV`. Submit the jobs from this folder after `mkdir -p logs`.

| Script | Input | Output |
|---|---|---|
| `29_plasma_genes_based_roi.R` (+ `.submit.sh`) | One `SampleID`. Reads that section's proseg cells and the all-cell annotation | Overview and per-setting ROI panels from the sweep, under `output/plasma_gene_roi_sweep/`. Does not write the final RDS. The parameters used for the final ROIs (`grid_length_x`, `ngrid_min`, `min_density`) are those in `data/04_scider_ROI/20260828_plasma_gene_roi_selected_params_v3.csv` |
| `30_plasma_gene_based_cutoff_selection.R` (+ `.submit.sh`) | Chosen row of `data/04_scider_ROI/20260828_plasma_gene_roi_selected_params_v3.csv` and the same cell tables | `<sample>_spe_roi.rds`, `<sample>_roi_assign.csv`, `<sample>_selected_params.csv` under `output/plasma_gene_roi_selected/` |
| `2026-08-28_hexbin_based_cell_counts_sample_roi_groups.Rmd` | `cell_annotation_no_T_contaminants.csv`; per-sample `*_roi_assign.csv`; CD4 obs; stroma label csv; CD8 obs; `all_samples.isBM.assigned.hex.csv`; `grand_color_table.csv` | `figures/2026-08-28_hexbin_based_cell_counts_sample_roi_groups/`: `cell_annotation_roi_hex.csv` and the hex cell-count tables used by the density plots |

### 04 Hex bins: `scripts/04_hexbin/`

Builds 40 µm hex expression objects, clusters them, and draws per-sample niche maps. The merged clustered object is in `data/03_hexbin_clustering/`. The per-sample hex SpatialExperiments are not shipped; scripts that need them read `HEX_SPE_ROOT`.

| Script | Input | Output |
|---|---|---|
| `29_get_hex_expr_obj.smk`, `29_submit.sh` | proseg `cells.csv.gz` per sample (`PROSEG_XENIUM_DIR`); calls the next script | `<sample>_hex_grid40expr_obj.rds` per sample |
| `2026-04-22_scider_hex_expr_sobj.R` | One sample's proseg cells and gene names | That sample's hex SpatialExperiment |
| `2026-04-23_bin_expr_cluster.R` | Section 1: the per-sample hex RDS files (`HEX_SPE_ROOT`, not shipped). Section 2: `data/03_hexbin_clustering/*.qs2` and the marker csv | Section 1 writes the merged `.qs2` and a UMAP to `output/hex_clustering/`. Section 2 writes the niche marker plot `figures/hexbin_clustering/…_markers.pdf` |
| `2026-04-30_render_hex_cluster_using_scider.R` | Merged `.qs2`, niche colors, `Sample_Meta.txt`, and each sample's hex RDS (`HEX_SPE_ROOT`) | `figures/hexbin_clustering/hex_persample/<cohort>_<sample>.pdf` and `.png` (`plotGrid`) |
| `assign_hex_cid_hexbin_cli.R` | A csv with `cell_id`, `SampleNameJoin`, `x_centroid`, `y_centroid` | Same rows plus `hex_cid` and `hex_id` (80 µm hexbin, one tiling per section) |
| `get_hex_profile.sh` | SLURM wrapper around the CLI. Expects `all_cells.obs.fig4a.csv`, which is not in this folder | `fig4_hexbin40_with_cid.csv` |

### 05 Analyses and manuscript figures: `scripts/05_R_analysis/`

#### Whole-bone pseudobulk DEGs: `01_whole_bone_pseudobulk_DEGs/`

| Script | Input | Output |
|---|---|---|
| `all_cells_create_pb.ipynb` | The filtered all-cell AnnData (not in this folder) and `helper_funs/` (not in this folder) | The three `data/01_all_cells/pb_…csv` tables |
| `2026-04-22_Whole_Sample_PB_DEG.Rmd` | Those three pseudobulk tables, `Sample_Meta.txt`, `grand_color_table.csv` | `figures/20260422_out/whole_sample/`: edgeR contrast tables, MDS, MA plots, UpSet, and `heatmap_data/heatmap_data_all_contrasts.rds` |

#### Hex-niche figures: `02_hexbin_clustering/`

The niche marker plot (`…_markers.pdf`) comes from `04_hexbin/2026-04-23_bin_expr_cluster.R` (section 2); the dot plot of the same genes comes from `20260710_hex_cluster_markers_dotplot.R` below.

| Script | Input | Output |
|---|---|---|
| `2026-05-18_plot-whole-sample_hex_based_ms.R` | Merged `.qs2`, niche colors, `Sample_Meta.txt`; per-sample hex RDS for the bone-marrow maps (`HEX_SPE_ROOT`) | `figures/hexbin_clustering/hex_based_ms_seurat_clusters.pdf` and `.png`, `…_bar.pdf`, marker dot plots (`…_addCd45` and the swapped-axis pair), and `hex_persample/isBM/<cohort>_<sample>.isBM.pdf` |
| `20260710_hex_cluster_markers_dotplot.R` | Merged `.qs2` and `…_markers.csv` | `figures/hexbin_clustering/hex_sbj_merged_hex_grid40expr_obj_clustered_markers_dotplot.pdf` (top 5 genes per niche) |

#### Cell-type composition: `03_celltype_composition_tests/`

| Script | Input | Output |
|---|---|---|
| `20251218_quasi_binomial_cell_type_proportion.R` | None by itself. Defines the quasi-binomial proportion tests and plot helpers | Sourced by the Rmd, the CD8 Rmd and the CD8 boxplot script |
| `2026-05-13_quasi_bin_fit_celltype_prop_cd4_split_Stroma_fix_msc_plasma.Rmd` | `cell_annotation_no_T_contaminants.csv`; CD4 obs csv; stroma label csv; `grand_color_table.csv` | `figures/2026_05_11_outs/`, including `01_whole_tissue_celltype_boxplots.pdf` and the other cohort proportion plots and test tables |

#### CD8 and stroma densities: `04_celltype_densities_CD8T_stroma/`

| Script | Input | Output |
|---|---|---|
| `2026-08-28_quasi_bin_fig_cd8_broad_types.Rmd` | `cell_annotation_no_T_contaminants.csv`; per-sample `*_roi_assign.csv`; CD8 obs csv; the proportion helpers | `figures/2026_08_28_outs/`: CD8 counts by sample and cohort, ROI and non-ROI count tables, and the plot/result csvs read by the CD8 boxplots |

#### Manuscript figure panels: `ms_figures/`

| Script | Input | Output |
|---|---|---|
| `Fig3/pb_degs_heatmaps.R` | `figures/20260422_out/whole_sample/heatmap_data/heatmap_data_all_contrasts.rds` | `figures/manuscript/fig3_heatmaps_combined_top80_BCMA_times.pdf` and `…_KLH_times.pdf` |
| `Fig5/Fig5_b_selected_stroma_genes_bulk_degs.R` | The same heatmap `.rds` | `figures/manuscript/fig3_heatmaps_combined_top80_{treatment_versus_control,BCMA_versus_NT,KLH_versus_NT}.pdf`, the top-50 and top-80 within-KLH and within-BCMA heatmaps, plus `fig5b_selected_genes_{long,logFC,adjP,logFC_adjP}.csv`, `fig5b_selected_genes_dotplot.pdf` and `fig5b_selected_genes_logFC_heatmap.pdf` |
| `Fig4/20260828_cd8t_boxplots.R` | Csvs in `figures/2026_08_28_outs/` (`plot_df_st_whole.csv`, `result_list_st_whole.csv`, and the non-ROI and ROI pairs); `grand_color_table.csv`; the proportion helpers | `figures/manuscript/fig4/cd8_aug2026/`, including `ms_1_whole_sample_boxplots_pval.pdf` and the ROI / non-ROI variants |
| `Fig4/dynverse_slingshot.R` | `data/20251124_cd8t_cells_add_labels_add_raw_counts.rds`. Sources `manual_dynverse_slingshot.R`. Needs a Singularity image cache (`SINGULARITY_CACHE_DIR`) and runs `devtools::install_github("dynverse/dyno")` | `figures/manuscript/cd8tcells_pseutime.pdf`. `dynverse.slingshot.noMyeloidnoCluster2.20K.root8.qs` is a saved trajectory in the same script folder |
| `Fig4/manual_dynverse_slingshot.R` | Called by the script above | Trajectory helpers; no standalone output |
| `Fig5/2026-08-27_fig5h.R` | `data/04_scider_ROI/cell_annotation_roi_hex.csv`; `all_samples.isBM.assigned.hex.csv`; niche colors; merged hex `.qs2` | `figures/manuscript/fig5_h_excl4_13_aug2026.csv` (selected-gene expression per ROI), niche plots under `figures/manuscript/fig3_hex/` (`hex_niche_celltype_{row,col}_norm.pdf`, `plasma_niche_degs_heatmap.pdf`), and the ROI hex preview `figures/manuscript/fig5_h_hex_roi_aug2026.png` |
| `Fig5/2026-08-27_fig5h_adding_tests_simply.R` | `figures/manuscript/fig5_h_excl4_13_aug2026.csv` | `figures/manuscript/fig5h_stats_simplify_aug2026_roi_level/`: design and contrast tables, paired-dot, forest, logFC heatmap and descriptive boxplot PDFs |
| `Fig5/cell_densities_tme_vs_nontme.R` | Boxplot data csvs in `figures/2026-08-28_hexbin_based_cell_counts_sample_roi_groups/` | ROI-level contrast tables, forest and boxplot PDFs in `figures/2026-08-31_hexbin_based_cell_counts_roi_level/` |
| `Fig5/cd8_subtypes_densities_tme_vs_nontme.R` | The CD8-subtype versions of those same tables | The CD8-subtype tables, forest and boxplot PDFs in `figures/2026-08-31_hexbin_based_cell_counts_roi_level/cd8_subtypes/` |
