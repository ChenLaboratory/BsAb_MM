## 2026-07-03_fig3_g.R
##
## Fig 3 (v2): combine + customise 3 of the whole-sample pseudobulk DEG
## heatmaps that were generated (and saved as .rds) in
## scripts/05_R_analysis/01_whole_bone_pseudobulk_DEGs/2026-04-22_Whole_Sample_PB_DEG.Rmd, under the "## Heatmaps" section.
##
## Each contrast keeps its OWN top-DEG gene list, its own row/column
## clustering and its own dendrogram - the three panels are simply drawn
## side-by-side and combined into one figure (they are NOT forced to share
## the same rows).

.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs/")

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(gridExtra)
  library(dplyr)
})

## Data root = the folder holding data/ and scripts/. Set MM_ROOT, or run from anywhere inside it.
proj_root <- Sys.getenv("MM_ROOT", unset = "")
if (!nzchar(proj_root)) {
  proj_root <- normalizePath(getwd())
  while (!file.exists(file.path(proj_root, "data", "Sample_Meta.txt")) && dirname(proj_root) != proj_root)
    proj_root <- dirname(proj_root)
}
if (!file.exists(file.path(proj_root, "data", "Sample_Meta.txt")))
  stop("Data root not found. Set MM_ROOT to the folder that contains data/ and scripts/.")

heatmap_data_all <- readRDS(
  file.path(
    proj_root,
    "figures/20260422_out/whole_sample/heatmap_data/heatmap_data_all_contrasts.rds"
  )
)

## All contrasts available to choose from (printed for convenience):
##  Day_3_KLH_vs_NT        Day_3_BCMA_vs_NT
##  Day_6_KLH_vs_NT        Day_6_BCMA_vs_NT
##  Day_24_KLH_vs_NT       Day_24_BCMA_vs_NT
##  Day_3_BCMA_vs_Day_3_KLH     Day_6_BCMA_vs_Day_6_KLH
##  Day_24_BCMA_vs_Day_24_KLH   Day_6_KLH_vs_Day_3_KLH
##  Day_24_KLH_vs_Day_6_KLH     Day_24_KLH_vs_Day_3_KLH
##  Day_6_BCMA_vs_Day_3_BCMA    Day_24_BCMA_vs_Day_6_BCMA
##  Day_24_BCMA_vs_Day_3_BCMA
message("Available contrasts:\n", paste(names(heatmap_data_all), collapse = "\n"))

## ---- EDIT HERE: pick exactly 3 contrasts to combine -----------------------
# selected_contrasts1 <- c(
#   "Day_3_BCMA_vs_Day_3_KLH",
#   "Day_6_BCMA_vs_Day_6_KLH",
#   "Day_24_BCMA_vs_Day_24_KLH"
# )

# selected_contrasts2 <- c(
#   "Day_3_BCMA_vs_NT",
#   "Day_6_BCMA_vs_NT",
#   "Day_24_BCMA_vs_NT"
# )
# selected_contrasts3 <- c(
#   "Day_3_KLH_vs_NT",
#   "Day_6_KLH_vs_NT",
#   "Day_24_KLH_vs_NT"
# )

selected_contrasts1 <- c(
  "Day_6_BCMA_vs_Day_3_BCMA",
  "Day_24_BCMA_vs_Day_6_BCMA",
  "Day_24_BCMA_vs_Day_3_BCMA"
)
selected_contrasts2<- c(
  "Day_6_KLH_vs_Day_3_KLH",
  "Day_24_KLH_vs_Day_6_KLH",
  "Day_24_KLH_vs_Day_3_KLH"
)

## -----------------------------------------------------------------------

# stopifnot(
#   "selected_contrasts must have length 3" = length(selected_contrasts) == 3,
#   "unknown contrast name(s)" = all(selected_contrasts %in% names(heatmap_data_all))
# )

pretty_label <- function(coef) {
  coef %>%
    gsub("_vs_", " vs. ", .) %>%
    gsub("_", " ", .)
}

## Shared Z-score colour scale across all 3 panels so they are comparable.
col_fun <- colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B"))

## Fixed, deterministic widths for the row dendrogram and row-name label
## area. These are the two components whose *auto*-computed width depends
## on content (gene name length) and therefore differed panel to panel.
## When 3 independently-sized heatmaps are later placed into a shared grid
## layout (see combine step below), any panel whose true required width
## exceeds its allotted column width gets silently squeezed - the row
## names/dendrogram are the first thing to disappear. Pinning these two
## components to fixed values makes each panel's total width fully
## predictable (`ncol(mat) * column_width_mm + ROW_DEND_MM + ROW_NAMES_MM`),
## so the panel_widths computed below are guaranteed to be sufficient.
ROW_DEND_MM <- 8
ROW_NAMES_MM <- 22

build_contrast_heatmap <- function(
    hd,
    col_fun,
    show_zscore_legend = FALSE,
    ## each contrast has its own pair of cohorts (different labels/colours),
    ## so - unlike the single shared Z-score legend - the Cohort legend
    ## needs to be shown on every panel
    show_annotation_legend = TRUE,
    column_width_mm = 4.2,
    row_height_mm = 3.1,
    ## keep only the n_top most significant genes. hd$matrix_scaled rows
    ## are already ordered by ascending adj.P.Val (see the Rmd's
    ## `arrange(adj.P.Val) %>% slice(1:80)`), and per-row z-scoring is
    ## unaffected by how many other genes are present, so truncating to
    ## the first n_top rows is equivalent to re-running with a smaller
    ## `slice(1:n_top)` upstream.
    n_top = NULL
) {
  mat <- hd$matrix_scaled
  if (!is.null(n_top)) {
    mat <- mat[seq_len(min(n_top, nrow(mat))), , drop = FALSE]
  }
  annotation_df <- hd$annotation
  
  ## use short SampleName for column labels instead of the long
  ## "<Cohort>_<SampleName>" rownames baked into the matrix by the Rmd
  colnames(mat) <- annotation_df[colnames(mat), "SampleName"]
  
  cohort_levels <- unique(annotation_df$Cohort)
  ha <- HeatmapAnnotation(
    Cohort = factor(annotation_df$Cohort, levels = cohort_levels),
    col = list(Cohort = hd$annotation_colors$Cohort[cohort_levels]),
    annotation_name_gp = gpar(fontsize = 8),
    simple_anno_size = unit(3, "mm"),
    show_legend = show_annotation_legend
  )
  
  n_genes <- nrow(mat)
  row_fontsize <- dplyr::case_when(
    n_genes > 60 ~ 9,
    n_genes > 40 ~ 9,
    TRUE         ~ 10
  )
  
  Heatmap(
    mat,
    name = "Z-score",
    col = col_fun,
    top_annotation = ha,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    column_split = factor(annotation_df$Cohort[colnames(mat)], levels = cohort_levels),
    cluster_column_slices = FALSE,
    show_row_names = TRUE,
    show_column_names = FALSE,
    row_names_gp = gpar(fontsize = row_fontsize, fontface = "italic",fontfamily = 'sans'),
    row_dend_width = unit(ROW_DEND_MM, "mm"),
    show_row_dend = FALSE,
    column_dend_height = unit(4,'mm'),
    row_names_max_width = unit(ROW_NAMES_MM, "mm"),
    column_names_gp = gpar(fontsize = 8),
    column_title = paste0(pretty_label(hd$coef), "\n(n = ", n_genes, " DEGs)"),
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    column_gap = unit(1, "mm"),
    width = unit(column_width_mm * ncol(mat), "mm"),
    height = unit(row_height_mm * n_genes, "mm"),
    show_heatmap_legend = show_zscore_legend,
    border = TRUE
  )
}

## Draw each heatmap into its own grob (independent row sets/clustering),
## then arrange them side-by-side into a single combined figure, and save
## to `out_file`. n_top = NULL keeps all saved DEGs (up to 80); pass e.g.
## n_top = 50 to render a version restricted to the 50 most significant
## genes per contrast (see build_contrast_heatmap()'s n_top argument).
ANNOTATION_LEGEND_MM <- 26  # room every panel needs for its own Cohort legend
ZSCORE_LEGEND_MM <- 20      # extra room the last panel needs for the Z-score legend
panel_margin_mm <- 6        # must mirror the fixed component widths used inside
                             # build_contrast_heatmap() (column_width_mm default = 5)
                             # plus a small margin, so every panel is given AT LEAST
                             # its true required width - no panel gets squeezed.

`%||%` <- function(a, b) if (is.null(a)) b else a

render_combined_heatmaps <- function(out_file, n_top = NULL,selected_contrasts=NULL) {
  heatmap_list <- lapply(seq_along(selected_contrasts), function(i) {
    coef <- selected_contrasts[i]
    build_contrast_heatmap(
      heatmap_data_all[[coef]],
      col_fun = col_fun,
      ## only the last panel repeats the Z-score legend -> reads as one
      ## shared colour-scale legend for the whole combined figure
      show_zscore_legend = (i == length(selected_contrasts)),
      ## every panel gets its OWN Cohort legend since the two cohorts (and
      ## their colours) being compared differ across contrasts
      show_annotation_legend = TRUE,
      n_top = n_top
    )
  })

  n_genes_used <- vapply(seq_along(selected_contrasts), function(i) {
    min(n_top %||% Inf, nrow(heatmap_data_all[[selected_contrasts[i]]]$matrix_scaled))
  }, numeric(1))

  heatmap_grobs <- lapply(seq_along(heatmap_list), function(i) {
    is_last <- i == length(heatmap_list)
    right_pad <- ANNOTATION_LEGEND_MM + if (is_last) ZSCORE_LEGEND_MM else 0
    grid.grabExpr(
      draw(
        heatmap_list[[i]],
        heatmap_legend_side = "right",
        annotation_legend_side = "right",
        ## every panel reserves room for its own Cohort legend; the last
        ## panel reserves extra room for the shared Z-score legend too
        padding = unit(c(2, right_pad, 6, 2), "mm")
      )
    )
  })

  panel_widths <- vapply(seq_along(heatmap_list), function(i) {
    mat_ncol <- ncol(heatmap_data_all[[selected_contrasts[i]]]$matrix_scaled)
    is_last <- i == length(heatmap_list)
    legend_extra <- ANNOTATION_LEGEND_MM + if (is_last) ZSCORE_LEGEND_MM else 0
    mat_ncol * 5 + ROW_DEND_MM + ROW_NAMES_MM + panel_margin_mm + legend_extra
  }, numeric(1))

  combined <- gridExtra::arrangeGrob(
    grobs = heatmap_grobs,
    ncol = length(heatmap_grobs),
    widths = panel_widths
  )

  fig_width <- sum(panel_widths) / 25.4 + 1
  fig_height <- max(n_genes_used) * 3 / 25.4 + 2.5

  grDevices::cairo_pdf(out_file, width = fig_width, height = fig_height)
  grid.newpage()
  grid.draw(combined)
  invisible(dev.off())
  message("Saved: ", out_file)
}

out_dir <- file.path(proj_root, "figures", "manuscript")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## full version - all saved DEGs (up to 80) per contrast
render_combined_heatmaps(
  out_file = file.path(out_dir, "fig3_heatmaps_combined_top80_BCMA_times.pdf"),
  n_top = 80,
  selected_contrasts = selected_contrasts1
)

render_combined_heatmaps(
  out_file = file.path(out_dir, "fig3_heatmaps_combined_top80_KLH_times.pdf"),
  n_top = 80,
  selected_contrasts = selected_contrasts2
)

# render_combined_heatmaps(
#   out_file = file.path(out_dir, "fig3_heatmaps_combined_top80_treatment_versus_control.pdf"),
#   n_top = NULL,
#   selected_contrasts = selected_contrasts1
# )

# render_combined_heatmaps(
#   out_file = file.path(out_dir, "fig3_heatmaps_combined_top80_BCMA_versus_NT.pdf"),
#   n_top = NULL,
#   selected_contrasts = selected_contrasts2
# )
# render_combined_heatmaps(
#   out_file = file.path(out_dir, "fig3_heatmaps_combined_top80_KLH_versus_NT.pdf"),
#   n_top = NULL,
#   selected_contrasts = selected_contrasts3
# )
# render_combined_heatmaps(
#   out_file = file.path(out_dir, "fig3_heatmaps_combined_top80_treatment_versus_control.pdf"),
#   n_top = NULL,
# ## additional version - top 50 most significant DEGs per contrast
# render_combined_heatmaps(
#   out_file = file.path(out_dir, "fig3_BCMA_versus_NT_heatmaps_combined_top50.pdf"),
#   n_top = 50
# )
