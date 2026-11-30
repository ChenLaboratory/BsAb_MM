## Jointly cluster all hex-based expression objects (one <sample>_hex_grid40expr_obj.rds per sample, from 29_get_hex_expr_obj.smk).
##
## Sections: (1) merge + Seurat clustering + qs_save — heavy, run when inputs change.
##           (2) qs_read + save meta/colors + marker plots — lighter; per-sample maps via SLURM.
.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs/")
## Section 1 needs per-sample SPE .rds (not shipped; set HEX_SPE_ROOT). Section 2 starts from the shipped .qs2.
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
## Per-sample hex SpatialExperiments (not shipped): <HEX_SPE_ROOT>/hex_sbj_<sample>/<sample>_hex_grid40expr_obj.rds
spe_root <- Sys.getenv("HEX_SPE_ROOT", unset = file.path(proj_root, "hex_per_sample"))
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(purrr)
library(tibble)
library(stringr)
library(readr)
## per-sample hex 29_get_hex_expr_obj.smk
# =============================================================================
# (1) Merge per-sample hex SPE objects and run Seurat clustering; write qs2
# =============================================================================
sample_names <- c('BCMA_109LT', 'BCMA_109RF', 'BCMA_113RF', 'BCMA_120LF', 'BCMA_120RF', 'BCMA_313',
                  'BCMA_337LL', 'BCMA_337RL', 'BCMA_343', 'BCMA_345', 'BCMA_347', 'BCMA_366', 'BCMA_368', 'BCMA_368LH',
                  'BCMA_368RT', 'KLH_315', 'KLH_344', 'KLH_354', 'KLH_354LT', 'KLH_358', 'KLH_360', 'KLH_367', 'KLH_373',
                  'KLH_376', 'KLH_417', 'NT_35', 'NT_37RF', 'NT_41', 'NT_42')

run_section1 <- file.exists(paste0(
  spe_root, "/hex_sbj_", sample_names[[1]], "/",
  sample_names[[1]], "_hex_grid40expr_obj.rds"
))
if (isTRUE(run_section1)) {
sec1_out <- "output/hex_clustering"  # re-run output; the shipped object stays in data/03_hexbin_clustering
dir.create(sec1_out, recursive = TRUE, showWarnings = FALSE)
library(SpatialExperiment)
sobj_list = lapply(sample_names, function(x) {
    res <- readRDS(paste0(spe_root, "/hex_sbj_", x, "/", x, "_hex_grid40expr_obj.rds"))
    res$SampleID <- x
    colnames(res) <- paste0(x,"_",colnames(res))
    res
})
row_data <- rowData(sobj_list[[1]])

counts_joined <- do.call(cbind, lapply(sobj_list, function(x){
     res <- assay(x)
     res <- res[(row_data$V2),]
     res
}))

coldata_list <- do.call(rbind, lapply(sobj_list, function(x) colData(x)))
sobj_merged = CreateSeuratObject( list(counts = counts_joined),
                                meta.data = coldata_list)

# Use Seurat workflow to cluster the hex bins
# Filter out none-gene features
dim(sobj_merged)
sobj_merged <- sobj_merged[row_data$V3== "Gene Expression",]
dim(sobj_merged)

# Calculate QC

# Normalize the counts
sobj_merged <- NormalizeData(sobj_merged)
# Find variable features
sobj_merged <- FindVariableFeatures(sobj_merged,nfeatures = 500)
# Scale the data
sobj_merged <- ScaleData(sobj_merged)
# Run PCA
sobj_merged <- RunPCA(sobj_merged)
# Run UMAP
sobj_merged <- FindNeighbors(sobj_merged,dims=1:10)

sobj_merged <- RunUMAP(sobj_merged,min_dist=0.1,dims =1:10)
# Run clustering
sobj_merged <- FindClusters(sobj_merged,algorithm=4,resolution = 0.5)

# Plot the clustering result
#sobj_merged$SampleID <- coldata_list
sobj_merged@meta.data <- cbind(sobj_merged@meta.data,coldata_list)
p_umap <- DimPlot(sobj_merged, group.by = "SampleID") +
  DimPlot(sobj_merged, group.by = "seurat_clusters")
ggsave(
  file.path(sec1_out, "hex_sbj_merged_hex_grid40expr_obj_clustered_umap.pdf"),
  p_umap, width = 14, height = 6
)
library(qs2)
# Save the clustering result
qs2::qs_save(sobj_merged, file = file.path(sec1_out, "hex_sbj_merged_hex_grid40expr_obj_clustered.qs2"))
} else {
  message("Skipping section 1: per-sample hex SPE .rds are not in this submission.")
}

# =============================================================================
# (2) Reload clustered object; export meta/colors for array jobs; marker plots
# =============================================================================
library(qs2)
## Section 2: start from the shipped clustered object (section 1 needs per-sample SPE .rds)
hex_data <- "data/03_hexbin_clustering"
sobj_merged  <- qs_read(file.path(hex_data, "hex_sbj_merged_hex_grid40expr_obj_clustered.qs2"))

# ---------------------------------------------------------------------------
# Export-only artifacts for SLURM array per-sample plots (lightweight I/O)
# ---------------------------------------------------------------------------
hex_expr_out <- "figures/hexbin_clustering"
if (!dir.exists(hex_expr_out)) dir.create(hex_expr_out, recursive = TRUE)
dir.create(file.path(hex_expr_out, "logs"), recursive = TRUE, showWarnings = FALSE)

# set a color palette
seurat_clusters_colors <- DiscretePalette(n = length(unique(sobj_merged@meta.data$seurat_clusters)))
names(seurat_clusters_colors) <- as.character(1:max(as.numeric(sobj_merged@meta.data$seurat_clusters)))

saveRDS(sobj_merged@meta.data, file.path(hex_expr_out, "hex_sbj_merged_hex_grid40expr_obj_clustered_meta.rds"))
saveRDS(seurat_clusters_colors, file.path(hex_expr_out, "hex_sbj_merged_hex_grid40expr_obj_clustered_colors.rds"))
writeLines(sample_names, file.path(hex_expr_out, "hex_cluster_plot_sample_names.txt"))

## Per-sample niche maps (plotGrid):
##   Rscript scripts/04_hexbin/2026-04-30_render_hex_cluster_using_scider.R

markers <- FindAllMarkers(sobj_merged, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, file = file.path(hex_expr_out, "hex_sbj_merged_hex_grid40expr_obj_clustered_markers.csv"))


library(readr)
library(dplyr)
library(ggplot2)
library(stringr)
markers <- read_csv(file.path(hex_data, "hex_sbj_merged_hex_grid40expr_obj_clustered_markers.csv"),
  show_col_types = FALSE
) |>
  mutate(cluster = factor(cluster, levels = sort(as.integer(unique(cluster)))))
top3 <- markers |>
  group_by(cluster) |>
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) |>
  ungroup() |>
  mutate(
    gene = factor(gene, levels = unique(gene)) # order rows appear (by cluster then rank)
  )
p_marker <- ggplot(top3, aes(y = gene, x = cluster)) +
  geom_point(aes(size = pct.1, color = avg_log2FC)) +
  scale_size_area(max_size = 8) +
  theme_bw(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    axis.text=element_text(color='black'),
    panel.grid.major = element_line(colour = "grey92")
  ) +
  labs(
    x = NULL,
    y = "Cluster",
    size = "pct.1",
    color = "avg log2 FC",
    title = "Top 5 genes per hex-based clusters"
  )+scale_color_gradient2(low='white',mid='orange',high='darkred',midpoint = 3) # Note: direction handles reversal


ggsave(file.path(hex_expr_out, "hex_sbj_merged_hex_grid40expr_obj_clustered_markers.pdf"),
       p_marker,height = 12,width = 6)

## The Seurat DotPlot of these genes is drawn by
## scripts/05_R_analysis/02_hexbin_clustering/20260710_hex_cluster_markers_dotplot.R