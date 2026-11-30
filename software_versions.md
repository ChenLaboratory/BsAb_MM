# Software versions

Recorded 2026-11-23 from the environment the scripts were run in: R 4.5.2 with packages in `renvs/`, and the `rapids_singlecell` Python environment. The scripts call `.libPaths()` on that library; on another machine, remove those lines and install the versions below.

## R 4.5.2 packages

`Used in`: `03` = `scripts/03_ROI_identification_scider`, `04` = `scripts/04_hexbin`, `05/<name>` = `scripts/05_R_analysis/<folder>` (`ms_figures` holds the Fig3/Fig4/Fig5 panels). Only packages the shipped scripts call directly are listed; their dependencies are not.

| Package | Version | Source | Used in |
|---|---|---|---|
| babelwhale | 1.2.0 | CRAN | 05/ms_figures |
| circlize | 0.4.16 | CRAN | 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| cluster | 2.1.8.1 | CRAN | 05/ms_figures |
| ComplexHeatmap | 2.24.1 | Bioconductor 3.21 | 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| data.table | 1.17.6 | CRAN | 03; 05/celltype_composition_tests; 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| devtools | 2.4.5 | CRAN | 05/ms_figures |
| doParallel | 1.0.17 | CRAN | 05/whole_bone_pseudobulk_DEGs |
| dplyr | 1.1.4 | CRAN | 03; 04; 05/celltype_composition_tests; 05/celltype_densities_CD8T_stroma; 05/hexbin_clustering; 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| dyno | 0.1.2 | GitHub: dynverse/dyno | 05/ms_figures |
| dynwrap | 1.3.0 | GitHub: dynverse/dynwrap | 05/ms_figures |
| edgeR | 4.6.3 | Bioconductor 3.21 | 05/celltype_composition_tests; 05/whole_bone_pseudobulk_DEGs |
| foreach | 1.5.2 | CRAN | 05/whole_bone_pseudobulk_DEGs |
| ggplot2 | 4.0.1 | CRAN | 03; 04; 05/celltype_composition_tests; 05/celltype_densities_CD8T_stroma; 05/hexbin_clustering; 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| ggpubr | 0.6.2 | CRAN | 03; 05/celltype_composition_tests; 05/ms_figures |
| ggrepel | 0.9.6 | CRAN | 05/whole_bone_pseudobulk_DEGs |
| gridExtra | 2.3 | CRAN | 03; 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| hexbin | 1.28.5 | CRAN | 03; 04; 05/ms_figures |
| igraph | 2.1.4 | CRAN | 05/ms_figures |
| irlba | 2.3.5.1 | CRAN | 05/ms_figures |
| janitor | 2.2.1 | CRAN | 05/ms_figures |
| jsonlite | 2.0.0 | CRAN | 03 |
| limma | 3.64.3 | Bioconductor 3.21 | 03; 05/celltype_composition_tests; 05/celltype_densities_CD8T_stroma; 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| Matrix | 1.7-4 | CRAN | 03; 04; 05/ms_figures |
| patchwork | 1.3.1 | CRAN | 04; 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| princurve | 2.1.6 | CRAN | 05/ms_figures |
| purrr | 1.0.4 | CRAN | 04; 05/ms_figures |
| qs2 | 0.1.7 | CRAN | 04; 05/hexbin_clustering; 05/ms_figures |
| readr | 2.1.5 | CRAN | 03; 04; 05/celltype_composition_tests; 05/celltype_densities_CD8T_stroma; 05/hexbin_clustering; 05/ms_figures |
| reshape2 | 1.4.4 | CRAN | 05/celltype_composition_tests; 05/celltype_densities_CD8T_stroma; 05/whole_bone_pseudobulk_DEGs |
| scales | 1.4.0 | CRAN | 05/ms_figures |
| sciderHex | 1.7.4 | not a Bioconductor release (see note 1) | 03; 04; 05/hexbin_clustering |
| Seurat | 5.3.0 | CRAN | 04; 05/hexbin_clustering; 05/ms_figures; 05/whole_bone_pseudobulk_DEGs |
| sf | 1.0-21 | CRAN | 03; 05/ms_figures |
| SingleCellExperiment | 1.30.1 | Bioconductor 3.21 | 03; 04; 05/whole_bone_pseudobulk_DEGs |
| slingshot | 2.16.0 | Bioconductor 3.21 | 05/ms_figures |
| SpatialExperiment | 1.18.1 | Bioconductor 3.21 | 03; 04; 05/hexbin_clustering; 05/whole_bone_pseudobulk_DEGs |
| stringr | 1.5.1 | CRAN | 04 |
| tibble | 3.3.0 | CRAN | 04; 05/ms_figures |
| tidyr | 1.3.1 | CRAN | 03; 04; 05/celltype_composition_tests; 05/celltype_densities_CD8T_stroma; 05/ms_figures |
| tidyverse | - | not installed in renvs/ (see note 2) | 05/ms_figures |
| tislingshot | 2.0.1 | GitHub: dynverse/ti_slingshot | 05/ms_figures |
| workflowr | 1.7.1 | CRAN | 05/whole_bone_pseudobulk_DEGs |

Install commands for the pinned versions:

```r
cran <- c(babelwhale = "1.2.0", circlize = "0.4.16", cluster = "2.1.8.1", data.table = "1.17.6", devtools = "2.4.5", doParallel = "1.0.17", dplyr = "1.1.4", foreach = "1.5.2", ggplot2 = "4.0.1", ggpubr = "0.6.2", ggrepel = "0.9.6", gridExtra = "2.3", hexbin = "1.28.5", igraph = "2.1.4", irlba = "2.3.5.1", janitor = "2.2.1", jsonlite = "2.0.0", Matrix = "1.7-4", patchwork = "1.3.1", princurve = "2.1.6", purrr = "1.0.4", qs2 = "0.1.7", readr = "2.1.5", reshape2 = "1.4.4", scales = "1.4.0", Seurat = "5.3.0", sf = "1.0-21", stringr = "1.5.1", tibble = "3.3.0", tidyr = "1.3.1", workflowr = "1.7.1")
for (p in names(cran)) remotes::install_version(p, cran[[p]])
BiocManager::install(c("ComplexHeatmap", "edgeR", "limma", "SingleCellExperiment", "slingshot", "SpatialExperiment"), version = "3.21")  # ComplexHeatmap 2.24.1, edgeR 4.6.3, limma 3.64.3, SingleCellExperiment 1.30.1, slingshot 2.16.0, SpatialExperiment 1.18.1
remotes::install_github("dynverse/dyno@c46102325bbfb50a8126da3c70086d05b9f13aad")  # dyno 0.1.2
remotes::install_github("dynverse/dynwrap@319bcfe3a0e38af45f368d2a53146165416d1a8a")  # dynwrap 1.3.0
remotes::install_github("dynverse/ti_slingshot@65248ecae4dbfa0b41a0c802fbe1f764ee5ce7a3")  # tislingshot 2.0.1
# sciderHex 1.7.4: see note 1
```

## Python environment `rapids_singlecell` (step 02, joint clustering; GPU)

Versions read from the environment directory.

| Package | Version |
|---|---|
| python | 3.12.11 |
| rapids-singlecell | 0.12.7 |
| scanpy | 1.11.0 |
| anndata | 0.11.4 |
| cudf / cuml | 25.4.0 |
| cupy | 13.4.1 |
| numpy | 2.0.2 |
| pandas | 2.2.3 |
| scipy | 1.16.0 |
| matplotlib | 3.10.3 |
| tqdm | 4.67.1 |

`05_R_analysis/01_whole_bone_pseudobulk_DEGs/all_cells_create_pb.ipynb` also imports `helper_funs`, which is not shipped; its kernel environment was not recorded.

## Command-line tools and modules

| Tool | Version | Where it is used |
|---|---|---|
| R | 4.5.2 (`module load R/4.5.2`) | all R scripts |
| ImageMagick | 7.1.1 | `sciderHex::plotGrid` |
| PROJ / GDAL / GEOS | 9.4.0 / 3.9.0 / 3.12.1 | `module load proj gdal geos` required to load `sf` (03 hex Rmd, `Fig5/2026-08-27_fig5h.R`) and used in the ROI and hex jobs (cluster default versions on 2026-11-23; the original jobs ran with the defaults of the day) |
| proseg | 2.0.5 | `01_resegmentation_proseg_xeniumranger` (`proseg`, `proseg-to-baysor`) |
| Xenium Ranger | 4.0 | `import-segmentation` in `02_lift_to_xenium.smk` |
| Snakemake | not recorded | `.smk` workflows in 01, 02 and 04 |
| Singularity | not recorded | `dyno`/`dynwrap` containers in `Fig4/dynverse_slingshot.R` |
