## Dot plot: top 5 marker genes per Seurat cluster (hex grid40)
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
.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs")
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(qs2)
  library(Seurat)
})

hex_dir <- "data/03_hexbin_clustering"
sobj_merged <- qs_read(file.path(hex_dir, "hex_sbj_merged_hex_grid40expr_obj_clustered.qs2"))
markers_csv <- file.path(hex_dir, "hex_sbj_merged_hex_grid40expr_obj_clustered_markers.csv")

markers <- read_csv(markers_csv, show_col_types = FALSE) |>
  mutate(cluster = factor(cluster, levels = sort(as.integer(unique(cluster)))))

top5 <- markers |>
  group_by(cluster) |>
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) |>
  ungroup()

top5_genes <- unique(as.character(top5$gene))
message("n clusters: ", n_distinct(top5$cluster),
        "; n unique genes: ", length(top5_genes))

p_dot <- DotPlot(
  sobj_merged,
  features = top5_genes,
  group.by = "seurat_clusters"
) +
  coord_flip() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.text = element_text(color = "black")
  ) +
  labs(title = "Top 5 marker genes per Seurat cluster")

out_dir <- "figures/hexbin_clustering"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "hex_sbj_merged_hex_grid40expr_obj_clustered_markers_dotplot.pdf")
ggsave(out_pdf, p_dot, height = 12, width = 8)
message("Saved: ", out_pdf)
