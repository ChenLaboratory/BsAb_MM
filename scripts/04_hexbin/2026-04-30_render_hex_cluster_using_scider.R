## Per-sample hex niche maps with sciderHex::plotGrid.
##
## Run from the data root (or set MM_ROOT and run from anywhere):
##   module load R/4.5.2 ImageMagick/7.1.1
##   Rscript scripts/04_hexbin/2026-04-30_render_hex_cluster_using_scider.R
## Per-sample SpatialExperiment .rds are not shipped. Set HEX_SPE_ROOT to the folder
## holding hex_sbj_<sample>/<sample>_hex_grid40expr_obj.rds (see 29_get_hex_expr_obj.smk).
.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs/")
## Data root = the folder holding data/ and scripts/. Set MM_ROOT, or run from anywhere inside it.
proj_root <- Sys.getenv("MM_ROOT", unset = "")
if (!nzchar(proj_root)) {
  proj_root <- normalizePath(getwd())
  while (!file.exists(file.path(proj_root, "data", "Sample_Meta.txt")) && dirname(proj_root) != proj_root)
    proj_root <- dirname(proj_root)
}
if (!file.exists(file.path(proj_root, "data", "Sample_Meta.txt")))
  stop("Data root not found. Set MM_ROOT to the folder that contains data/ and scripts/.")
setwd(proj_root)
suppressPackageStartupMessages({
  library(SpatialExperiment)
  library(Seurat)
  library(ggplot2)
  library(qs2)
})

sample_names <- c(
  "BCMA_109LT", "BCMA_109RF", "BCMA_113RF", "BCMA_120LF", "BCMA_120RF", "BCMA_313",
  "BCMA_337LL", "BCMA_337RL", "BCMA_343", "BCMA_345", "BCMA_347", "BCMA_366", "BCMA_368",
  "BCMA_368LH", "BCMA_368RT", "KLH_315", "KLH_344", "KLH_354", "KLH_354LT", "KLH_358",
  "KLH_360", "KLH_367", "KLH_373", "KLH_376", "KLH_417", "NT_35", "NT_37RF", "NT_41", "NT_42"
)

hex_data <- "data/03_hexbin_clustering"
out_dir <- "figures/hexbin_clustering/hex_persample"
sample_meta_file <- "data/Sample_Meta.txt"
## Per-sample hex SpatialExperiments (not shipped): <HEX_SPE_ROOT>/hex_sbj_<sample>/<sample>_hex_grid40expr_obj.rds
spe_root <- Sys.getenv("HEX_SPE_ROOT", unset = file.path(proj_root, "hex_per_sample"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sobj_merged <- qs_read(file.path(
  hex_data, "hex_sbj_merged_hex_grid40expr_obj_clustered.qs2"
))
seurat_clusters_colors <- readRDS(file.path(
  hex_data, "hex_sbj_merged_hex_grid40expr_obj_clustered_colors.rds"
))
sample_meta <- read.table(sample_meta_file, header = TRUE)
sample_name_to_cohort <- setNames(sample_meta$Cohort, sample_meta$SampleName)
cluster_by_cell <- setNames(
  as.character(sobj_merged$seurat_clusters),
  colnames(sobj_merged)
)

scider_obj_list <- lapply(sample_names, function(x) {
  spe_path <- file.path(spe_root, paste0("hex_sbj_", x), paste0(x, "_hex_grid40expr_obj.rds"))
  if (!file.exists(spe_path)) {
    stop("Missing per-sample hex SPE: ", spe_path)
  }
  res <- readRDS(spe_path)
  res$SampleID <- x
  colnames(res) <- paste0(x, "_", colnames(res))
  colData(res) <- cbind(colData(res), spatialCoords(res))
  res$seurat_clusters <- cluster_by_cell[colnames(res)]
  res
})

plot_one <- function(g) {
  sciderHex::plotGrid(
    g,
    group.by = "seurat_clusters",
    cols = seurat_clusters_colors
  ) +
    scale_fill_manual(values = seurat_clusters_colors)
}

for (g in scider_obj_list) {
  xbins <- g@metadata$grid_info$xbins
  cohort <- sample_name_to_cohort[g$SampleID[1]]
  pdf_path <- file.path(out_dir, paste0(cohort, "_", g$SampleID[1], ".pdf"))
  pdf(pdf_path, width = xbins / 20)
  print(plot_one(g))
  dev.off()
  message("Wrote ", pdf_path)
}

for (g in scider_obj_list) {
  xbins <- g@metadata$grid_info$xbins
  shape <- g@metadata$grid_info$shape
  cohort <- sample_name_to_cohort[g$SampleID[1]]
  png_path <- file.path(out_dir, paste0(cohort, "_", g$SampleID[1], ".png"))
  png(png_path, width = xbins * 20, height = xbins * 20 * shape, res = 300)
  print(plot_one(g))
  dev.off()
  message("Wrote ", png_path)
}
message("Per-sample plotGrid maps written to ", out_dir)
