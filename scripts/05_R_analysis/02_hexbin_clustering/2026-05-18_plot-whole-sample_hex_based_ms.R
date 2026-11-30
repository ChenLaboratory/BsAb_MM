## Whole-sample hex-bin clustering figures: UMAP, composition bar, marker dot plot,
## and per-sample bone-marrow vs non-BM maps (sciderHex::plotGrid).
##
## Run from the data root (or set MM_ROOT and run from anywhere):
##   module load R/4.5.2 ImageMagick/7.1.1
##   Rscript scripts/05_R_analysis/02_hexbin_clustering/2026-05-18_plot-whole-sample_hex_based_ms.R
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

library(qs2)
library(Seurat)
library(ggplot2)
library(dplyr)
library(SpatialExperiment)

hex_data <- "data/03_hexbin_clustering"
out_dir <- "figures/hexbin_clustering"
sample_meta_file <- "data/Sample_Meta.txt"
## Per-sample hex SpatialExperiments (not shipped): <HEX_SPE_ROOT>/hex_sbj_<sample>/<sample>_hex_grid40expr_obj.rds
spe_root <- Sys.getenv("HEX_SPE_ROOT", unset = file.path(proj_root, "hex_per_sample"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
isbm_dir <- file.path(out_dir, "hex_persample", "isBM")
dir.create(isbm_dir, recursive = TRUE, showWarnings = FALSE)

sobj_merged <- qs_read(file.path(
  hex_data, "hex_sbj_merged_hex_grid40expr_obj_clustered.qs2"
))
seurat_clusters_colors <- readRDS(file.path(
  hex_data, "hex_sbj_merged_hex_grid40expr_obj_clustered_colors.rds"
))
sobj_merged$seurat_clusters <- factor(
  sobj_merged$seurat_clusters,
  levels = rev(c(
    "1", "7", "12", "13", "14", "2", "3", "4", "10", "5", "6", "8", "9", "11"
  ))
)

## UMAP of hex niches
png(
  file.path(out_dir, "hex_based_ms_seurat_clusters.png"),
  width = 5, height = 5, units = "in", res = 300
)
print(
  DimPlot(sobj_merged, group.by = "seurat_clusters") +
    scale_color_manual(values = seurat_clusters_colors) +
    NoAxes() + ggtitle("") + coord_equal() +
    guides(shape = guide_legend(override.aes = list(size = 5)))
)
dev.off()
pdf(file.path(out_dir, "hex_based_ms_seurat_clusters.pdf"), width = 5, height = 5)
print(
  DimPlot(sobj_merged, group.by = "seurat_clusters") +
    scale_color_manual(values = seurat_clusters_colors) +
    NoAxes() + ggtitle("") + coord_equal() +
    guides(shape = guide_legend(override.aes = list(size = 5)))
)
dev.off()

pdf(file.path(out_dir, "hex_based_ms_seurat_clusters_bar.pdf"), width = 10, height = 5)
print(
  sobj_merged@meta.data %>%
    ggplot() +
    geom_bar(mapping = aes(x = SampleID, fill = seurat_clusters), position = "fill") +
    scale_fill_manual(values = seurat_clusters_colors) +
    theme(axis.text.x = element_text(angle = 90))
)
dev.off()

## Dot plot (marker genes by hex cluster)
marker_genes <- c(
  "Sdc1", "Xbp1", "Jchain",
  "Fcnb", "Trfc", "Cd19",
  "Stab2", "Flt4", "Emcn",
  "Mmp13", "Cfh", "Ctsk", "Dkk1", "Sost",
  "Itga2b", "Pf4",
  "Des", "Car3",
  "Cd3g", "Cd8a", "Gzmb",
  "Aspn", "Thbs4",
  "Ptprc"
)
marker_genes <- intersect(marker_genes, rownames(sobj_merged))
if (length(marker_genes) == 0L) {
  stop("None of the requested marker genes are present in the object.")
}
limit_range <- c(2, 6)
p_dot_base <- DotPlot(
  sobj_merged, features = marker_genes,
  group.by = "seurat_clusters", scale = FALSE,
  dot.min = 0.1
) +
  scale_color_distiller(
    palette = "Reds",
    direction = 1,
    limits = limit_range,
    oob = scales::squish
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(hjust = 1, vjust = 0.5, color = "black"),
    panel.grid = element_blank()
  ) +
  labs(x = NULL, y = NULL, title = NULL)
p_dot <- p_dot_base + coord_flip()
ggsave(
  file.path(out_dir, "hex_based_ms_marker_dotplot_addCd45.png"),
  p_dot, width = 6, height = 5, units = "in", dpi = 300
)
ggsave(
  file.path(out_dir, "hex_based_ms_marker_dotplot_addCd45.pdf"),
  p_dot, width = 6, height = 5
)
p_dot_swap <- p_dot_base
ggsave(
  file.path(out_dir, "hex_based_ms_marker_dotplot_addCd45_swap.png"),
  p_dot_swap, width = 7, height = 5, units = "in", dpi = 300
)
ggsave(
  file.path(out_dir, "hex_based_ms_marker_dotplot_addCd45_swap.pdf"),
  p_dot_swap, width = 7, height = 5
)

## Per-sample BM vs non-BM maps. Clusters 4, 6, 9, 10 are outside BM.
none_interesting_areas_by_hex_clusters <- c("4", "6", "9", "10")
coldata_all <- sobj_merged@meta.data
sample_names <- c(
  "BCMA_109LT", "BCMA_109RF", "BCMA_113RF", "BCMA_120LF", "BCMA_120RF", "BCMA_313",
  "BCMA_337LL", "BCMA_337RL", "BCMA_343", "BCMA_345", "BCMA_347", "BCMA_366", "BCMA_368",
  "BCMA_368LH", "BCMA_368RT", "KLH_315", "KLH_344", "KLH_354", "KLH_354LT", "KLH_358",
  "KLH_360", "KLH_367", "KLH_373", "KLH_376", "KLH_417", "NT_35", "NT_37RF", "NT_41", "NT_42"
)
sample_meta <- read.table(sample_meta_file, header = TRUE)
sample_name_to_cohort <- setNames(sample_meta$Cohort, sample_meta$SampleName)

scider_obj_list <- lapply(sample_names, function(x) {
  spe_path <- file.path(spe_root, paste0("hex_sbj_", x), paste0(x, "_hex_grid40expr_obj.rds"))
  if (!file.exists(spe_path)) {
    stop("Missing per-sample hex SPE: ", spe_path)
  }
  res <- readRDS(spe_path)
  res$SampleID <- x
  colnames(res) <- paste0(x, "_", colnames(res))
  colData(res) <- cbind(colData(res), spatialCoords(res))
  res$seurat_clusters <- coldata_all[colnames(res), "seurat_clusters"]
  res$is_BM <- ifelse(
    res$seurat_clusters %in% none_interesting_areas_by_hex_clusters,
    "None_BM", "BM"
  )
  res
})
for (g in scider_obj_list) {
  xbins <- g@metadata$grid_info$xbins
  cohort <- sample_name_to_cohort[g$SampleID[1]]
  pdf_path <- file.path(isbm_dir, paste0(cohort, "_", g$SampleID[1], ".isBM.pdf"))
  pdf(pdf_path, width = xbins / 20)
  print(sciderHex::plotGrid(g, group.by = "is_BM"))
  dev.off()
  message("Wrote ", pdf_path)
}
message("Whole-sample hex figures written to ", out_dir)
