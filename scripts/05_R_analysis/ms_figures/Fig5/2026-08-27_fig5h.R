## fig 5 h, ROI.nonROI sample, (BM area only), expression of genes 
## Hex profiles across samples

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
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(hexbin)
  library(limma)
  library(sf)
  library(qs2)
  library(Seurat)
  
})
# Matched Cell to Hex ids.
cell_roi_hex_label <- data.table::fread(
  file.path(proj_root, "data/04_scider_ROI/cell_annotation_roi_hex.csv")
)

cd8_subtype_levels <- c("Naive_like","Early_activated", "Trans_prolif.","Trans_eff.","Stem_like","Terminally_differentiated" )
unique(cell_roi_hex_label$corrected_tier1_t_tier2[cell_roi_hex_label$corrected_tier1_t_tier2 %in% cd8_subtype_levels])

## 
cell_roi_hex_label$corrected_tier1_t_tier2_with_cd8_subtype <- cell_roi_hex_label$corrected_tier1_t_tier2

cell_roi_hex_label$corrected_tier1_t_tier2[cell_roi_hex_label$corrected_tier1_t_tier2 %in% cd8_subtype_levels] <- 'Cd8_High'


isBM_assigned <- data.table::fread(
  file.path(proj_root, "data/all_samples.isBM.assigned.hex.csv")
)
colors <- readRDS(file.path(
  proj_root,
  "data/03_hexbin_clustering/hex_sbj_merged_hex_grid40expr_obj_clustered_colors.rds"
))

# Gene expression across hex
sobj_merged  <- qs_read(file.path(
  proj_root,
  "data/03_hexbin_clustering/hex_sbj_merged_hex_grid40expr_obj_clustered.qs2"
))
dir.create("figures/manuscript/fig3_hex", recursive = TRUE, showWarnings = FALSE)
dir.create("figures/manuscript", recursive = TRUE, showWarnings = FALSE)
dim(cell_roi_hex_label)
dim(sobj_merged)
dim(isBM_assigned)
## check Niche 4 should be included
table(isBM_assigned$is_BM,isBM_assigned$seurat_clusters)
cell_roi_hex_label <- cell_roi_hex_label %>% 
  left_join( isBM_assigned[,c('node','SampleID','seurat_clusters')],
             by=c('nearest_hex_node' = 'node',
                  'sample_id' = 'SampleID' ))
cell_roi_hex_label$seurat_clusters <- as.character(cell_roi_hex_label$seurat_clusters)
sample_to_hex_df <- table(cell_roi_hex_label$sample_id,cell_roi_hex_label$seurat_clusters)
celltype_to_hex_df <- 
  table(cell_roi_hex_label$corrected_tier1_t_tier2,cell_roi_hex_label$seurat_clusters)
cohort_levels <- c(
  "NT",
  "Day_3_KLH", "Day_3_BCMA",
  "Day_6_KLH", "Day_6_BCMA",
  "Day_24_KLH", "Day_24_BCMA"
)
hex_levels <-  c(
  "1",'7','12','13','14','2','3','4','10','5','6','8','9','11')
celltype_to_hex_plot_df <- as.data.frame(celltype_to_hex_df) %>%
  dplyr::rename(
    cell_type = Var1,
    seurat_clusters = Var2,
    n_cells = Freq
  ) %>%
  mutate(
    cell_type = factor(cell_type, levels = rownames(celltype_to_hex_df)),
    seurat_clusters = factor(as.character(seurat_clusters), levels = hex_levels)
  ) %>%
  group_by(cell_type) %>%
  mutate(row_prop = n_cells / sum(n_cells)) %>%
  ungroup() %>%
  group_by(seurat_clusters) %>%
  mutate(col_prop = n_cells / sum(n_cells)) %>%
  ungroup() %>%
  mutate(
    x_id = as.integer(seurat_clusters),
    y_id = as.integer(cell_type)
  )
n_clusters <- length(levels(celltype_to_hex_plot_df$seurat_clusters))
n_celltypes <- length(levels(celltype_to_hex_plot_df$cell_type))
celltype_to_hex_plot_df$seurat_clusters <-
  factor(as.character(celltype_to_hex_plot_df$seurat_clusters),
         levels =hex_levels)
celltype_forest_labels <- c(
  "Vessel" = "EC - Sinusoidal",
  "Arteriolar" = "EC - Arteriolar",
  "Arterial_vessel" = "EC - Arterial",
  "Mac_stroma" = "Cxcl12+ Monocyte",
  "Lepr_MSC" = "Lepr+ MSC",
  "Lepr_MSC_Col12a1" = "Col12a1+ Lepr+ MSC"
)
 

celltype_order <- rev(c(
  "Plasma cells",
  "Cd8_High",
  "Cd4_Foxp3_Neg",
  "Cd4_Foxp3_Pos",
  "NK",
  "B cells",
  "DC",
  "Monocyte",
  "Macrophage",
  "Early myeloid",
  "Late myeloid",
  "Megakaryocytes",
  "HSPC",
  "Red cells",
  "Cxcl12+ Monocyte",
  "Lepr+ MSC",
  "Col12a1+ Lepr+ MSC",
  "EC - Arterial",
  "EC - Arteriolar",
  "EC - Sinusoidal",
  "Osteo_MSC",
  "Fibrocartilage",
  "Bone",
  "Muscle"
))

row_norm_plot <- celltype_to_hex_plot_df %>% mutate( 
  cell_type_disp = dplyr::recode(as.character(.data$cell_type), !!!celltype_forest_labels),
)%>% mutate(cell_type_disp = factor(cell_type_disp,levels = celltype_order)) %>% filter(row_prop>0.01) %>%
  ggplot( 
    aes(x = seurat_clusters, y = cell_type_disp)) +
  geom_point(aes(fill = log(n_cells), size = row_prop),shape=21,color='black') +
  scale_fill_gradient(name = "log(n_cells)", low = "grey85", high = "darkblue") +
  scale_size_continuous(name = "Row proportion") +
  labs(
    x = "Hex niches",
    y = "Cell type",
    title = "Row-normalized (within cell type)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5,vjust = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.5)
  )

col_norm_plot <-  celltype_to_hex_plot_df %>% mutate( 
  cell_type_disp = dplyr::recode(as.character(.data$cell_type), !!!celltype_forest_labels),
)%>% mutate(cell_type_disp = factor(cell_type_disp,levels = celltype_order)) %>%
  ggplot(aes(x = seurat_clusters, y = cell_type_disp))+
  geom_point(aes(color = log(n_cells), size = col_prop)) +
  scale_color_gradient(name = "log(n_cells)", low = "grey85", high = "#08519c") +
  scale_size_continuous(name = "Column proportion") +
  labs(
    x = "Hex niches",
    y = "Cell type",
    title = "Column-normalized (within Hex niches)"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5,vjust = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.5)
  )
ggsave(
  "figures/manuscript/fig3_hex/hex_niche_celltype_row_norm.pdf",
  row_norm_plot, width = 8, height = 7
)
ggsave(
  "figures/manuscript/fig3_hex/hex_niche_celltype_col_norm.pdf",
  col_norm_plot, width = 8, height = 7
)


## heatmap contrasting the 1, 7, 12,13, 14
clusters_of_interest <- c("1", "7", "12", "13", "14")

sobj_interest <- subset(
  sobj_merged,
  subset = seurat_clusters %in% clusters_of_interest
)
Idents(sobj_interest) <- "seurat_clusters"
Idents(sobj_interest) <- factor(
  as.character(Idents(sobj_interest)),
  levels = clusters_of_interest
)

markers_interest <- FindAllMarkers(
  object = sobj_interest,
  only.pos = TRUE,
  logfc.threshold = 0.25,
  min.pct = 0.1,
  test.use = "wilcox"
)

top_markers_interest <- markers_interest %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 15, with_ties = FALSE) %>%
  ungroup()

top_heatmap_genes <- unique(top_markers_interest$gene)

target_n <- 5000
group_var <- "seurat_clusters"

meta <- sobj_interest@meta.data |>
  tibble::rownames_to_column("cell")

sample_sizes <- meta |>
  count(seurat_clusters) |>
  mutate(n_sample = round(n / sum(n) * target_n))

# Named vector: names are groups, values are sample sizes
n_per_group <- setNames(sample_sizes$n_sample, sample_sizes$seurat_clusters)

set.seed(123)
cells_use <- unlist(lapply(names(n_per_group), function(g) {
  cells <- meta$cell[meta$seurat_clusters == g]
  sample(cells, min(length(cells), n_per_group[g]))
}))
sample_id_to_cohort <- cell_roi_hex_label %>%
  distinct(sample_id, Cohort) 
sobj_interest$Cohort <- sample_id_to_cohort$Cohort[match(sobj_interest$SampleID,sample_id_to_cohort$sample_id)]

sobj_interest$combined <- paste0(sobj_interest$seurat_clusters,"_",sobj_interest$Cohort)
clusters_of_interest <- c("1", "7", "12", "13", "14")

cohort_levels <- c(
  "NT",
  "Day_3_KLH", "Day_3_BCMA",
  "Day_6_KLH", "Day_6_BCMA",
  "Day_24_KLH", "Day_24_BCMA"
)

desired_levels <- c(t(outer(clusters_of_interest, cohort_levels, paste, sep = "_")))

desired_levels
sobj_interest$combined <- factor(sobj_interest$combined,
                                 levels =desired_levels)
p_heatmap <- DoHeatmap(
  object = subset(sobj_interest, cells = cells_use),
  features = top_heatmap_genes,
  group.by = c("seurat_clusters"),
  group.colors = colors,
  disp.min = -2,
  disp.max = 2
) +
  labs(title = "Top differentially expressed genes: clusters 1, 7, 12, 13, 14") +
  theme(axis.text.y = element_text(size = 6))
ggsave(
  "figures/manuscript/fig3_hex/plasma_niche_degs_heatmap.pdf",
  p_heatmap, width = 12, height = 6
)
#unique(sobj_interest$combined)
# DoHeatmap(
#   object = subset(sobj_interest, cells = cells_use),
#   features = top_heatmap_genes,
#   group.by = c("combined")
#   # 
#   # disp.min = -2,
#   # disp.max = 2
# ) +
#   labs(title = "Top differentially expressed genes: clusters 1, 7, 12, 13, 14") +
#   theme(axis.text.y = element_text(size = 12))

## further exclude Niche 4 / 13 due to their Bone genes affecting Col12a1 quantification
hex_roi_label_excl4_13 <- cell_roi_hex_label %>%
  dplyr::filter((as.character(.data$is_BM) == "BM"),
                !(.data$seurat_clusters %in% c(4,13))) %>%
  dplyr::group_by(.data$sample_id, .data$nearest_hex_node, .data$Cohort) %>%
  dplyr::summarise(
    n_cells_hex = dplyr::n(),
    n_roi_cells = sum(!is.na(.data$roi)),
    n_nonroi_cells = sum(is.na(.data$roi)),
    n_sample_roi_groups = dplyr::n_distinct(
      .data$sample_id_roi[!is.na(.data$roi) & !is.na(.data$sample_id_roi)]
    ),
    sample_id_roi_single = dplyr::first(
      unique(.data$sample_id_roi[!is.na(.data$roi) & !is.na(.data$sample_id_roi)]),
      default = NA_character_
    ),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    isROI_Bin = dplyr::case_when(
      as.character(.data$Cohort) == "NT" ~ "NT_whole",
      .data$n_roi_cells == 0 ~ "nonROI",
      .data$n_sample_roi_groups == 1 ~ .data$sample_id_roi_single,
      TRUE ~ "mixed"
    ),
    unique_hex_id = paste0(.data$sample_id, "_", .data$nearest_hex_node)
  )


# Attach hex ROI labels to Seurat hex expression object
sobj_meta <- sobj_merged@meta.data
sobj_meta$barcode <- rownames(sobj_meta)

sobj_meta <- sobj_meta %>%
  dplyr::mutate(
    unique_hex_id = paste0(.data$SampleID, "_", .data$node)
  ) %>%
  dplyr::left_join(
    hex_roi_label_excl4_13 %>%
      dplyr::select(
        .data$unique_hex_id,
        .data$isROI_Bin,
        .data$Cohort,
        .data$n_cells_hex
      ),
    by = "unique_hex_id"
  )

# 1. Create a summarized dataframe with the center coordinates for each label group
label_centers <- sobj_meta %>% sample_frac(0.1) %>%
  mutate(roi_col = sub(".*_", "", isROI_Bin)) %>%
  group_by(roi_col,SampleID) %>%
  mutate(
    mean_x = mean(node_x, na.rm = TRUE),
    mean_y = mean(node_y, na.rm = TRUE)
  )

# 2. Build the plot
lowres_hex_roi <- ggplot(label_centers, aes(x = node_x, y = node_y)) +
  geom_point(aes(color = roi_col),size=0.1) +  # Plots all the individual points
  geom_text(
    data = label_centers,                       # Uses the summarized centroid data
    aes(x = mean_x, y = mean_y, label = roi_col),
    hjust = 0.5, vjust = 0.5,                   # Explicitly centers the text horizontally & vertically
    size = 3, 
  )+
  facet_wrap(.~SampleID,ncol=8)+theme(legend.position = 'None')+
  coord_equal()+theme_classic()+
  scale_color_manual(values = DiscretePalette(n=12))+scale_y_reverse()+
  guides(color = guide_legend(override.aes = list(size = 5)))


ggsave(filename = './figures/manuscript/fig5_h_hex_roi_aug2026.png',
       lowres_hex_roi,width = 16,height = 16)
# Keep hexes with clear labels: NT, nonROI, or a single named sample ROI group
sobj_roi_hex <- sobj_meta %>%
  dplyr::filter(
    .data$isROI_Bin == "NT_whole" |
      .data$isROI_Bin == "nonROI" |
      grepl("-ROI_[0-9]+$", as.character(.data$isROI_Bin))
  )
selected_genes <- c('Podxl','Col12a1','Cd34','Sparcl1','Sdc1','Ly6d',
                    'Cdh5', 'Emcn', 'Stab2','Nes','Cxcl12','Lepr')
# 2) Summarise selected gene expression for each ROI group per sample
expr_mat <- tryCatch(
  as.data.frame(
    t(as.matrix(Seurat::GetAssayData(sobj_merged, layer = "counts")[selected_genes, , drop = FALSE]))
  ),
  error = function(e) {
    as.data.frame(
      t(as.matrix(Seurat::GetAssayData(sobj_merged, slot = "counts")[selected_genes, , drop = FALSE]))
    )
  }
)
expr_mat$barcode <- rownames(expr_mat)
total_expr_mat <- t(as.matrix(Seurat::GetAssayData(sobj_merged, layer = "counts")[, , drop = FALSE]))
hex_node_sum <- data.frame(total_counts = rowSums(total_expr_mat),
                           barcode = names(rowSums(total_expr_mat)))
cohort_levels <- c(
  "NT",
  "Day_3_KLH", 
  "Day_6_KLH", 
  "Day_24_KLH", "Day_3_BCMA","Day_6_BCMA","Day_24_BCMA"
)
gene_roi_sample_summary <- sobj_roi_hex %>%
  dplyr::inner_join(expr_mat, by = "barcode") %>%
  dplyr::left_join(hex_node_sum, by = "barcode") %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(selected_genes),
    names_to = "gene",
    values_to = "expr"
  ) %>%
  dplyr::group_by(
    .data$SampleID,
    .data$Cohort,
    .data$isROI_Bin,
    .data$gene
  ) %>%
  dplyr::summarise(
    sum_count_expr = sum(.data$expr, na.rm = TRUE),
    sum_count_roi = sum(.data$total_counts),
    n_hex = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Cohort = factor(as.character(.data$Cohort), levels = cohort_levels),
    gene = factor(.data$gene, levels = selected_genes),
    roi_group = as.character(.data$isROI_Bin),
    region_group = dplyr::case_when(
      .data$roi_group == "NT_whole" ~ "NT",
      .data$roi_group == "nonROI" ~ "nonROI",
      grepl("-ROI_[0-9]+$", .data$roi_group) ~ "ROI",
      TRUE ~ NA_character_
    ),
    region_group = factor(.data$region_group, levels = c("NT", "nonROI", "ROI")),
    # Keep each named ROI as its own plotting unit (not collapsed per sample)
    point_unit = dplyr::case_when(
      .data$region_group == "ROI" ~ .data$roi_group,
      TRUE ~ as.character(.data$SampleID)
    )
  )

gene_roi_sample_summary$log2CPM <- log2(
  gene_roi_sample_summary$sum_count_expr / gene_roi_sample_summary$sum_count_roi * 1e6
)
gene_roi_sample_summary$log2CP10K <- log2(
  gene_roi_sample_summary$sum_count_expr / gene_roi_sample_summary$n_hex * 1e4
)
gene_roi_sample_summary %>% write.csv("./figures/manuscript/fig5_h_excl4_13_aug2026.csv")

