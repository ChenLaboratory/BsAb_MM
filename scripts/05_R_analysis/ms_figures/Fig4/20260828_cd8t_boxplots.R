# whole_sample based, Cd8 t cell; composition changes
.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs/")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
  library(limma)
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
out_dir <- file.path(proj_root, "figures", "2026_08_28_outs")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

source(file.path(
  proj_root,
  "scripts/05_R_analysis/03_celltype_composition_tests/20251218_quasi_binomial_cell_type_proportion.R"
))

cohort_levels <- c(
  "NT",
  "Day_3_KLH", "Day_3_BCMA",
  "Day_6_KLH", "Day_6_BCMA",
  "Day_24_KLH", "Day_24_BCMA"
)
x_labels <- c(
  "NT"    = "NT\n0",
  "Day_3_KLH"  = "-\n3",
  "Day_3_BCMA" = "+\n3",
  "Day_6_KLH"  = "-\n6",
  "Day_6_BCMA" = "+\n6",
  "Day_24_KLH" = "-\n24",
  "Day_24_BCMA"= "+\n24"
)
x_labels_variant <- c(
  "NT"    = "NT\n0",
  "Day_3_KLH"  = "-\n3",
  "Day_6_KLH"  = "-\n6",
  "Day_24_KLH" = "-\n24",
  "Day_3_BCMA" = "+\n3",
  "Day_6_BCMA" = "+\n6",
  "Day_24_BCMA"= "+\n24"
)
cohort_levels_variant <- names(x_labels_variant)
color_df <- readr::read_csv(file.path(proj_root, "data", "grand_color_table.csv"), show_col_types = FALSE)
color_dict <- color_df$hex_code
names(color_dict) <- color_df$label_name

fig_out_dir <- file.path(proj_root, "figures", "manuscript", "fig4", "cd8_aug2026")
dir.create(fig_out_dir, recursive = TRUE, showWarnings = FALSE)

save_pdf_plot <- function(plot_obj, filename, width = 12, height = 10) {
  ggplot2::ggsave(
    filename = file.path(fig_out_dir, filename),
    plot = plot_obj,
    device = grDevices::cairo_pdf,
    width = width,
    height = height,
    units = "in"
  )
}

# Proportion axes are bounded in [0, 1]; the extra headroom added for
# stacked significance brackets can otherwise push scales::pretty_breaks()
# past 100%, which is meaningless for a proportion. Drop any such breaks.
pct_breaks <- function(n = 3) {
  function(lims) {
    br <- scales::pretty_breaks(n = n)(lims)
    br[br >= 0 & br <= 1]
  }
}

make_contrasts_full <- function(design) {
  limma::makeContrasts(
    Day_3_KLH_vs_NT = CohortDay_3_KLH - CohortNT,
    Day_3_BCMA_vs_NT = CohortDay_3_BCMA - CohortNT,
    Day_3_BCMA_vs_Day_3_KLH = CohortDay_3_BCMA - CohortDay_3_KLH,
    Day_6_BCMA_vs_Day_6_KLH = CohortDay_6_BCMA - CohortDay_6_KLH,
    Day_24_BCMA_vs_Day_24_KLH = CohortDay_24_BCMA - CohortDay_24_KLH,
    Day_6_BCMA_vs_Day_3_BCMA = CohortDay_6_BCMA - CohortDay_3_BCMA,
    Day_6_KLH_vs_Day_3_KLH = CohortDay_6_KLH - CohortDay_3_KLH,
    Day_24_KLH_vs_Day_6_KLH = CohortDay_24_KLH - CohortDay_6_KLH,
    Day_24_BCMA_vs_Day_6_BCMA = CohortDay_24_BCMA - CohortDay_6_BCMA,
    Day_24_KLH_vs_NT = CohortDay_24_KLH - CohortNT,
    Day_24_BCMA_vs_NT = CohortDay_24_BCMA - CohortNT,
    levels = design
  )
}

run_diffprop_list <- function(counts, design, contr, row_label_col) {
  result_list <- list()
  for (ctr in colnames(contr)) {
    diff_test <- diffProp(y = counts, design = design, contrast = contr[, ctr])
    diff_test$contr <- ctr
    diff_test[[row_label_col]] <- rownames(diff_test)
    result_list[[ctr]] <- diff_test
  }
  df <- do.call(rbind, result_list)
  df$Cohort1 <- sapply(strsplit(gsub("_vs_", ",", df$contr), ","), `[[`, 1L)
  df$Cohort2 <- sapply(strsplit(gsub("_vs_", ",", df$contr), ","), `[[`, 2L)
  df
}

sample_roi_meta_from_matrix <- function(count_mat, roi_and_cell_type) {
  cn <- colnames(count_mat)
  data.frame(
    sample_roi_name = cn,
    Cohort = roi_and_cell_type$Cohort[match(cn, roi_and_cell_type$sample_id_roi)],
    roi = roi_and_cell_type$roi[match(cn, roi_and_cell_type$sample_id_roi)],
    row.names = cn,
    stringsAsFactors = FALSE
  )
}

plot_prop_boxplots_pval <- function(plot_df, result_list_df, facet_col, cohort_levels, color_dict) {
  pval_df <- result_list_df %>%
    dplyr::mutate(
      group1 = Cohort1,
      group2 = Cohort2,
      label = paste0("p = ", signif(FDR, 2))
    )
  y_positions <- plot_df %>%
    dplyr::group_by(.data[[facet_col]]) %>%
    dplyr::summarise(y.position = max(Proportion, na.rm = TRUE) * 1.1, .groups = "drop")
  pval_df <- dplyr::left_join(pval_df, y_positions, by = facet_col) %>%
    dplyr::mutate(
      label = dplyr::case_when(
        FDR < 0.001 ~ "***",
        FDR < 0.01 ~ "**",
        FDR < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    ) %>%
    dplyr::filter(FDR < 0.05) %>%
    dplyr::group_by(.data[[facet_col]]) %>%
    dplyr::arrange(FDR) %>%
    dplyr::mutate(
      y.position = y.position + (dplyr::row_number() - 1L) * 0.05 * y.position
    ) %>%
    dplyr::ungroup()
  
  plot_df %>%
    dplyr::mutate(Cohort = factor(Cohort, levels = cohort_levels)) %>%
    ggplot(aes(x = Cohort, y = Proportion, fill = Cohort)) +
    geom_boxplot(median.linewidth =0.5,outlier.shape = 21) +
    scale_fill_manual(values = color_dict) +
    facet_wrap(as.formula(paste("~", facet_col)),ncol=1, scale = "free_y",
               axis.labels = 'all_y',axes = 'all_x') +
    stat_pvalue_manual(
      pval_df,
      label = "label",
      xmin = "Cohort1",
      xmax = "Cohort2",
      y.position = "y.position",
      tip.length = 0.01,
      size = 4
    ) +
    theme_classic(base_size = 15) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 11, color = "black"),
      axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, color = "black", size = 12),
      axis.text.y = element_text(color = "black"),
      axis.title = element_text(face = "bold", color = "black"),
      axis.line = element_line(linewidth = 0.45, color = "black"),
      axis.ticks = element_line(linewidth = 0.45, color = "black"),
      panel.spacing = grid::unit(0.8, "lines"),
      plot.margin = margin(t = 6, r = 16, b = 6, l = 6)
    )
  
}

plot_prop_boxplots_grid <- function(plot_df, result_list_df, facet_row, facet_col, cohort_levels, color_dict) {
  pval_df <- result_list_df %>%
    dplyr::mutate(
      group1 = Cohort1,
      group2 = Cohort2
    )
  y_positions <- plot_df %>%
    dplyr::group_by(.data[[facet_row]]) %>%
    dplyr::summarise(y.position = max(Proportion, na.rm = TRUE) * 1.1, .groups = "drop")
  pval_df <- dplyr::left_join(pval_df, y_positions, by = facet_row) %>%
    dplyr::mutate(
      label = dplyr::case_when(
        FDR < 0.001 ~ "***",
        FDR < 0.01 ~ "**",
        FDR < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    ) %>%
    dplyr::filter(FDR < 0.05) %>%
    dplyr::group_by(.data[[facet_row]], .data[[facet_col]]) %>%
    dplyr::arrange(FDR) %>%
    dplyr::mutate(
      y.position = y.position + (dplyr::row_number() - 1L) * 0.05 * y.position
    ) %>%
    dplyr::ungroup()
  
  plot_df %>%
    dplyr::mutate(Cohort = factor(Cohort, levels = cohort_levels)) %>%
    ggplot(aes(x = Cohort, y = Proportion, fill = Cohort)) +
    geom_boxplot(linewidth = 0.5, median.linewidth =0.5,outlier.shape = 21) +
    scale_fill_manual(values = color_dict) +
    facet_grid(
      rows = vars(.data[[facet_row]]),
      cols = vars(.data[[facet_col]]),
      scales = "free_y",
      axes = "all",
      axis.labels = "margins"
    ) +
    stat_pvalue_manual(
      pval_df,
      label = "label",
      xmin = "Cohort1",
      xmax = "Cohort2",
      y.position = "y.position",
      tip.length = 0.01,
      size = 4
    ) +
    theme_classic(base_size = 15) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 11, color = "black"),
      axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, color = "black", size = 12),
      axis.text.y = element_text(color = "black"),
      axis.title = element_text(face = "bold", color = "black"),
      axis.line = element_line(linewidth = 0.45, color = "black"),
      axis.ticks = element_line(linewidth = 0.45, color = "black"),
      panel.spacing.x = grid::unit(0.8, "lines"),
      panel.spacing.y = grid::unit(2.2, "lines"),
      plot.margin = margin(t = 6, r = 16, b = 6, l = 6)
    )
}
cd8_label_levels <- c("Naive_like","Early_activated", "Trans_prolif.","Trans_eff.","Stem_like","Terminally_differentiated" ) 
facet_y_max <- c()
# ---------------------------------------------------------------------------
# Overall, whole-sample level. Ignore ROI; Composition changes of CD8 subtypes
# ---------------------------------------------------------------------------
message(" loading CSVs ...")
plot_df_st_whole_f <- readr::read_csv(
  file.path(out_dir, "plot_df_st_whole.csv"),
  show_col_types = FALSE
)
result_list_st_whole_f <- readr::read_csv(
  file.path(out_dir, "result_list_st_whole.csv"),
  show_col_types = FALSE
)
plot_df_st_whole_f$cd8t_labels <-
  factor(plot_df_st_whole_f$cd8t_labels,
         levels = cd8_label_levels)

result_list_st_whole_f$cd8t_labels <-
  factor(result_list_st_whole_f$cd8t_labels,
         levels = cd8_label_levels)

p19 <- plot_prop_boxplots_pval(
  plot_df_st_whole_f, result_list_st_whole_f,
  "cd8t_labels", cohort_levels, color_dict
)
p19
save_pdf_plot(p19 +
                scale_x_discrete(
                  labels = x_labels
                )+scale_y_continuous(
                  labels = scales::label_percent(accuracy = 1),
                  expand = ggplot2::expansion(mult = c(0.05, 0.1)),breaks = pct_breaks(3)
                ), "ms_1_whole_sample_boxplots_pval.pdf", width = 3.5, height = 14)
message("Wrote ms_1_whole_sample_boxplots_pval.pdf")
save_pdf_plot(
  plot_prop_boxplots_pval(
    plot_df_st_whole_f, result_list_st_whole_f,
    "cd8t_labels", cohort_levels_variant, color_dict
  ) +
    scale_x_discrete(labels = x_labels_variant) +
    scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0.05, 0.1)), breaks = pct_breaks(3)
    ),
  "ms_1_whole_sample_boxplots_pval_variant.pdf", width = 3.5, height = 14
)
message("Wrote ms_1_whole_sample_boxplots_pval_variant.pdf")

# ---------------------------------------------------------------------------
# Figure 23: nonROI (CSV-only)
# ---------------------------------------------------------------------------
message("Figure 23: loading CSVs ...")
plot_df_nr_st <- readr::read_csv(
  file.path(out_dir, "plot_df_nr_st.csv"),
  show_col_types = FALSE
)
result_list_nr_st <- readr::read_csv(
  file.path(out_dir, "result_list_nr_st.csv"),
  show_col_types = FALSE
)
plot_df_nr_st$cd8t_labels <- factor(plot_df_nr_st$cd8t_labels,
                                    levels = cd8_label_levels)
result_list_nr_st$cd8t_labels <- factor(result_list_nr_st$cd8t_labels,
                                        levels = cd8_label_levels)

p23 <- plot_prop_boxplots_pval(
  plot_df_nr_st, result_list_nr_st,
  "cd8t_labels", cohort_levels, color_dict
)
save_pdf_plot(p23+
                scale_x_discrete(
                  labels = x_labels
                )+scale_y_continuous(
                  labels = scales::label_percent(accuracy = 1),
                  expand = ggplot2::expansion(mult = c(0.05, 0.1)),breaks = pct_breaks(3)
                ), "ms_2_nonroi_boxplots_pval.pdf", width = 3, height = 14)
message("Wrote ms_2_nonroi_boxplots_pval.pdf")
save_pdf_plot(
  plot_prop_boxplots_pval(
    plot_df_nr_st, result_list_nr_st,
    "cd8t_labels", cohort_levels_variant, color_dict
  ) +
    scale_x_discrete(labels = x_labels_variant) +
    scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0.05, 0.1)), breaks = pct_breaks(3)
    ),
  "ms_2_nonroi_boxplots_pval_variant.pdf", width = 3, height = 14
)
message("Wrote ms_2_nonroi_boxplots_pval_variant.pdf")

# ---------------------------------------------------------------------------
# ROI 
# ---------------------------------------------------------------------------
message(" loading CSVs ...")
plot_df_st_roi_f <- readr::read_csv(
  file.path(out_dir, "plot_df_st_roi.csv"),
  show_col_types = FALSE
)
result_list_st_roi_f <- readr::read_csv(
  file.path(out_dir, "result_list_st_roi.csv"),
  show_col_types = FALSE
)
plot_df_st_roi_f$cd8t_labels <-
  factor(plot_df_st_roi_f$cd8t_labels,
         levels = cd8_label_levels)

result_list_st_roi_f$cd8t_labels <-
  factor(result_list_st_roi_f$cd8t_labels,
         levels = cd8_label_levels)

p19 <- plot_prop_boxplots_pval(
  plot_df_st_roi_f, result_list_st_roi_f,
  "cd8t_labels", cohort_levels, color_dict
)
p19
save_pdf_plot(p19 +
                scale_x_discrete(
                  labels = x_labels
                )+scale_y_continuous(
                  labels = scales::label_percent(accuracy = 1),
                  expand = ggplot2::expansion(mult = c(0.05, 0.1)),breaks = pct_breaks(3)
                ), "ms_3_in_ROI_boxplots_pval.pdf", width = 3.5, height = 14)
message("Wrote ms_3_in_ROI_boxplots_pval.pdf")
save_pdf_plot(
  plot_prop_boxplots_pval(
    plot_df_st_roi_f, result_list_st_roi_f,
    "cd8t_labels", cohort_levels_variant, color_dict
  ) +
    scale_x_discrete(labels = x_labels_variant) +
    scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0.05, 0.1)), breaks = pct_breaks(3)
    ),
  "ms_3_in_ROI_boxplots_pval_variant.pdf", width = 3.5, height = 14
)
message("Wrote ms_3_in_ROI_boxplots_pval_variant.pdf")

# ---------------------------------------------------------------------------
# Combined: ROI | nonROI in two columns; shared y-axis per subtype row
# ---------------------------------------------------------------------------
message("Building combined ROI/nonROI grid ...")
plot_df_grid <- dplyr::bind_rows(
  plot_df_st_roi_f %>% dplyr::mutate(Region = "ROI") %>%
    dplyr::select(Proportion, cd8t_labels, Cohort, Region),
  plot_df_nr_st %>% dplyr::mutate(Region = "nonROI") %>%
    dplyr::select(Proportion, cd8t_labels, Cohort, Region)
) %>%
  dplyr::mutate(
    Region = factor(Region, levels = c("ROI", "nonROI")),
    cd8t_labels = factor(cd8t_labels, levels = cd8_label_levels)
  )

result_grid <- dplyr::bind_rows(
  result_list_st_roi_f %>% dplyr::mutate(Region = "ROI"),
  result_list_nr_st %>% dplyr::mutate(Region = "nonROI")
) %>%
  dplyr::mutate(
    Region = factor(Region, levels = c("ROI", "nonROI")),
    cd8t_labels = factor(cd8t_labels, levels = cd8_label_levels)
  )

p_grid <- plot_prop_boxplots_grid(
  plot_df_grid, result_grid,
  "cd8t_labels", "Region", cohort_levels, color_dict
)
save_pdf_plot(
  p_grid +
    scale_x_discrete(labels = x_labels) +
    scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0.05, 0.1)),
      breaks = pct_breaks(3)
    ),
  "ms_4_roi_nonroi_grid_boxplots_pval.pdf",
  width = 5,
  height = 14
)
message("Wrote ms_4_roi_nonroi_grid_boxplots_pval.pdf")
save_pdf_plot(
  plot_prop_boxplots_grid(
    plot_df_grid, result_grid,
    "cd8t_labels", "Region", cohort_levels_variant, color_dict
  ) +
    scale_x_discrete(labels = x_labels_variant) +
    scale_y_continuous(
      labels = scales::label_percent(accuracy = 1),
      expand = ggplot2::expansion(mult = c(0.05, 0.1)),
      breaks = pct_breaks(3)
    ),
  "ms_4_roi_nonroi_grid_boxplots_pval_variant.pdf",
  width = 5,
  height = 14
)
message("Wrote ms_4_roi_nonroi_grid_boxplots_pval_variant.pdf")

celltype_count_nonROI <- read_csv(file.path(out_dir, "celltype_count_nonroi_cd8.csv"))
celltype_count_ROI <- read_csv(file.path(out_dir, "counts_cd8t_roi.csv"))

