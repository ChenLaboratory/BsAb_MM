
# 2026-08_31_stroma_figure_f_adding_tests_roi_level.R
# ROI-level variant of 2026-08_31_stroma_figure_f_adding_tests.R
# Individual ROIs per sample are kept as model units (not aggregated to mouse).
# F1 still blocks on SampleID so ROI vs nonROI is compared within mouse.
# Mean cell number in ROI bins versus nonROI bins.
# NT -> KLH series (Day3, Day6, Day24) -> BCMA series (Day3, Day6, Day24)
#
# Input:
#   figures/2026-08-28_hexbin_based_cell_counts_sample_roi_groups/*.data.csv
#   written by scripts/03_ROI_identification_scider/2026-08-28_hexbin_based_cell_counts_sample_roi_groups.Rmd
# Output folder:
#   figures/2026-08-31_hexbin_based_cell_counts_roi_level
.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs/")

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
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
indir <- file.path(
  proj_root,
  "figures",
  "2026-08-28_hexbin_based_cell_counts_sample_roi_groups"
)
outdirs <- c(
  file.path(
    proj_root,
    "figures",
    "2026-08-31_hexbin_based_cell_counts_roi_level"
  )
)

if (!dir.exists(indir)) {
  stop("Input directory does not exist: ", indir)
}
for (od in outdirs) {
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
}

cohort_levels_alt <- c(
  "NT",
  "Day_3_KLH", "Day_6_KLH", "Day_24_KLH",
  "Day_3_BCMA", "Day_6_BCMA", "Day_24_BCMA"
)
x_labels <- c(
  "NT"    = "NT\n",
  "Day_3_KLH"  = "-\n3",
  "Day_3_BCMA" = "+\n3",
  "Day_6_KLH"  = "-\n6",
  "Day_6_BCMA" = "+\n6",
  "Day_24_KLH" = "-\n24",
  "Day_24_BCMA"= "+\n24"
)
cohort_display_labels <- c(
  NT = "NT",
  Day_3_KLH = "Day 3 KLH",
  Day_3_BCMA = "Day 3 BCMA",
  Day_6_KLH = "Day 6 KLH",
  Day_6_BCMA = "Day 6 BCMA",
  Day_24_KLH = "Day 24 KLH",
  Day_24_BCMA = "Day 24 BCMA"
)

format_celltype_label <- function(x) {
  out <- gsub("_", " ", x, fixed = TRUE)
  out <- gsub("Tcells", "T cells", out, fixed = TRUE)
  out
}
sig_star <- function(fdr) {
  dplyr::case_when(
    is.na(fdr)  ~ "",
    fdr < 0.001 ~ "***",
    fdr < 0.01  ~ "**",
    fdr < 0.05  ~ "*",
    TRUE        ~ ""
  )
}

publication_theme <- function(base_size = 12) {
  ggplot2::theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11, color = "black"),
    axis.text.x = element_text(angle = 0, hjust =0.2, vjust = 0, color = "black", size = 12),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(face = "bold", color = "black"),
    axis.line = element_line(linewidth = 0.45, color = "black"),
    axis.ticks = element_line(linewidth = 0.45, color = "black"),
    panel.spacing = grid::unit(0.8, "lines"),
    plot.margin = margin(t = 6, r = 16, b = 6, l = 6)
  )
}

save_plot_pdf <- function(plot_obj, filename, width = 18, height = 8) {
  for (od in outdirs) {
    ggplot2::ggsave(
      filename = file.path(od, filename),
      plot = plot_obj,
      device = grDevices::cairo_pdf,
      width = width,
      height = height,
      units = "in"
    )
    message("Saved: ", file.path(od, filename))
  }
}

write_table_csv <- function(df, filename) {
  for (od in outdirs) {
    fp <- file.path(od, filename)
    write.csv(as.data.frame(df), fp, row.names = FALSE)
    message("Wrote: ", fp)
  }
}

required_cols <- c("Cohort", "cell_type", "mean_n_cells", "hex_region_plot")

read_plot_data <- function(filename) {
  fp <- file.path(indir, filename)
  if (!file.exists(fp)) {
    stop("Missing input CSV: ", fp)
  }
  dat <- readr::read_csv(fp, show_col_types = FALSE)
  missing_cols <- setdiff(required_cols, colnames(dat))
  if (length(missing_cols) > 0) {
    stop("Missing required column(s) in ", filename, ": ", paste(missing_cols, collapse = ", "))
  }
  dat
}

region_group_color_values <- c(NT = "cyan", nonROI = "magenta", ROI = "#009b1c")
region_group_color_labels <- c(NT = "NT", nonROI = "Non-ROI", ROI = "ROI")

# ggplot2 boxplot hinges (quantile type 7) and Tukey whiskers. Identity
# boxplots keep hidden outliers out of the trained y scale.
tukey_box_stats <- function(x, coef = 1.5) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(data.frame(
      ymin = NA_real_, lower = NA_real_, middle = NA_real_,
      upper = NA_real_, ymax = NA_real_
    ))
  }
  qs <- stats::quantile(x, probs = c(0, 0.25, 0.5, 0.75, 1), names = FALSE, type = 7)
  iqr <- qs[4] - qs[2]
  fence_lo <- qs[2] - coef * iqr
  fence_hi <- qs[4] + coef * iqr
  data.frame(
    ymin = min(x[x >= fence_lo]),
    lower = qs[2],
    middle = qs[3],
    upper = qs[4],
    ymax = max(x[x <= fence_hi])
  )
}

prep_roi_plot_df <- function(dat, x_levels) {
  dat %>%
    dplyr::filter(.data$hex_region_plot %in% c("nonROI", "ROI")) %>%
    dplyr::mutate(
      Cohort = factor(as.character(.data$Cohort), levels = x_levels),
      region_group = dplyr::if_else(
        as.character(.data$Cohort) == "NT",
        "NT",
        as.character(.data$hex_region_plot)
      ),
      region_group = factor(.data$region_group, levels = c("NT", "nonROI", "ROI"))
    )
}

build_grouped_roi_nonroi_plot <- function(dat, x_levels, title_txt) {
  box_dat <- prep_roi_plot_df(dat, x_levels) %>%
    dplyr::group_by(.data$cell_type, .data$Cohort, .data$region_group) %>%
    dplyr::summarise(tukey_box_stats(.data$mean_n_cells), .groups = "drop")
  box_dat %>%
    ggplot(aes(x = Cohort, fill = region_group)) +
    geom_boxplot(
      aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax),
      stat = "identity",
      position = position_dodge2(width = 0.8, padding = 0.4, preserve = "single"),
      width = 0.8,
      linewidth = 0.1
    ) +
    
    facet_wrap(
      ~cell_type,
      scales = "free_y",
      axes='all',
      axis.labels = 'all_y',
      labeller = ggplot2::labeller(cell_type = format_celltype_label)
    ) +
    scale_fill_manual(values = region_group_color_values, labels = region_group_color_labels) +
    scale_color_manual(values = region_group_color_values, labels = region_group_color_labels) +
    scale_x_discrete(labels = cohort_display_labels) +
    labs(
      title = title_txt,
      x = "Cohort",
      y = "Mean cells per hex (within sample region)",
      fill = "Group",
      color = "Group"
    ) + theme_classic(base_size = 12) +
    
    publication_theme(base_size = 12) +
    theme(legend.position = "bottom") +scale_x_discrete(limits = x_levels,
                                                        labels = x_labels, drop = FALSE)
}

plot_df_roi_nonroi_raw <- read_plot_data("hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.data.csv")
cd8_subtype_levels <- c("Naive_like","Early_activated", "Trans_prolif.","Trans_eff.","Stem_like","Terminally_differentiated" )
unique(plot_df_roi_nonroi_raw$cell_type[plot_df_roi_nonroi_raw$cell_type %in% cd8_subtype_levels])

## 
plot_df_roi_nonroi_raw$cell_type_with_cd8_subtype <- plot_df_roi_nonroi_raw$cell_type

plot_df_roi_nonroi_raw$cell_type[plot_df_roi_nonroi_raw$cell_type %in% cd8_subtype_levels] <- 'Cd8_High'

unique(plot_df_roi_nonroi_raw$cell_type)
plot_df_roi_nonroi_raw <- plot_df_roi_nonroi_raw %>% filter(cell_type != 'Muscle')

if (!all(c("sample_id", "n_hex_bins", "point_unit") %in% colnames(plot_df_roi_nonroi_raw))) {
  stop("Expected columns sample_id, n_hex_bins, and point_unit are missing from region-level input.")
}

# Recoding CD8 subtypes to Cd8_High leaves one row per subtype per ROI.
# Sum those within each ROI so Cd8_High is a single unit, matching the
# mouse-level script's intended cell-type collapse (without mouse aggregation).
plot_df_roi_nonroi_raw <- plot_df_roi_nonroi_raw %>%
  dplyr::group_by(
    .data$Cohort, .data$sample_id, .data$cell_type,
    .data$hex_region_plot, .data$point_unit
  ) %>%
  dplyr::summarise(
    n_cells = sum(.data$n_cells, na.rm = TRUE),
    n_hex_bins = dplyr::first(.data$n_hex_bins),
    .groups = "drop"
  ) %>%
  dplyr::mutate(mean_n_cells = .data$n_cells / .data$n_hex_bins)

dim(plot_df_roi_nonroi_raw)
# Keep each ROI (point_unit) within a sample as its own model unit.
# NT samples share the label NT_whole, so RoiUnit is sample_id|point_unit.
model_df <- plot_df_roi_nonroi_raw %>%
  dplyr::mutate(
    Cohort = factor(as.character(.data$Cohort), levels = cohort_levels_alt),
    cell_type = as.character(.data$cell_type),
    region_group = dplyr::if_else(
      as.character(.data$Cohort) == "NT",
      "NT",
      as.character(.data$hex_region_plot)
    ),
    region_group = factor(.data$region_group, levels = c("NT", "nonROI", "ROI")),
    SampleID = as.character(.data$sample_id),
    RoiUnit = paste(as.character(.data$sample_id), as.character(.data$point_unit), sep = "|"),
    area = as.numeric(.data$n_hex_bins),
    count = n_cells
  ) %>%
  dplyr::filter(!is.na(.data$region_group), !is.na(.data$Cohort), !is.na(.data$cell_type)) %>%
  dplyr::mutate(
    Cohort = factor(as.character(.data$Cohort), levels = cohort_levels_alt),
    region_group = factor(as.character(.data$region_group), levels = c("NT", "nonROI", "ROI"))
  )

if (any(!is.finite(model_df$area) | model_df$area <= 0)) {
  stop("Non-positive area values detected in model input.")
}

design_tbl <- model_df %>%
  dplyr::group_by(.data$Cohort, .data$region_group) %>%
  dplyr::summarise(
    n_mice = dplyr::n_distinct(.data$SampleID),
    n_roi_units = dplyr::n_distinct(.data$RoiUnit),
    n_celltypes = dplyr::n_distinct(.data$cell_type),
    n_roi_celltype_units = dplyr::n(),
    area_min = min(.data$area, na.rm = TRUE),
    area_max = max(.data$area, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(.data$Cohort, .data$region_group)
write_table_csv(design_tbl, "design_table_celltype_tests_roi_level.csv")
write_table_csv(model_df, "roi_level_celltype_counts.csv")

test_contrast <- function(fit, weights, contrast, family_label, cell_type_label) {
  V <- stats::vcov(fit)
  b <- stats::coef(fit)
  nm <- rownames(V)
  if (is.null(nm)) nm <- names(b)
  if (!all(names(weights) %in% nm)) return(NULL)
  
  cv <- stats::setNames(numeric(length(nm)), nm)
  cv[names(weights)] <- weights
  
  est <- sum(cv * b[nm])
  se <- sqrt(drop(t(cv) %*% V %*% cv))
  if (!is.finite(se) || se <= 0) return(NULL)
  
  dfr <- stats::df.residual(fit)
  tt <- est / se
  data.frame(
    cell_type = cell_type_label,
    family = family_label,
    contrast = contrast,
    log2FC = est / log(2),
    CI_low = (est - stats::qt(0.975, dfr) * se) / log(2),
    CI_high = (est + stats::qt(0.975, dfr) * se) / log(2),
    SE_log2 = se / log(2),
    statistic = tt,
    df = dfr,
    PValue = 2 * stats::pt(-abs(tt), dfr),
    stringsAsFactors = FALSE
  )
}
run_contrasts <- function(fit, contrast_list, cell_type_label) {
  if (!length(contrast_list)) return(NULL)
  res <- lapply(names(contrast_list), function(nm) {
    spec <- contrast_list[[nm]]
    test_contrast(fit, spec$weights, nm, spec$family, cell_type_label)
  })
  res <- res[!vapply(res, is.null, logical(1))]
  if (!length(res)) return(NULL)
  do.call(rbind, res)
}

timepoints <- c("Day_3", "Day_6", "Day_24")
f2_order <- as.vector(t(outer(timepoints, c("KLH", "BCMA"), paste, sep = "_")))

all_results <- list()
for (ct in sort(unique(model_df$cell_type))) {
  dat_ct <- model_df %>% dplyr::filter(.data$cell_type == ct)
  
  paired_mice_ct <- dat_ct %>%
    dplyr::filter(.data$region_group %in% c("ROI", "nonROI")) %>%
    dplyr::distinct(.data$SampleID, .data$Cohort, .data$region_group) %>%
    dplyr::count(.data$SampleID, .data$Cohort, name = "n_regions") %>%
    dplyr::filter(.data$n_regions == 2)
  
  cohorts_paired_ct <- cohort_levels_alt[cohort_levels_alt %in% unique(as.character(paired_mice_ct$Cohort))]
  cohorts_paired_ct <- setdiff(cohorts_paired_ct, "NT")
  paired_dat_ct <- dat_ct %>%
    dplyr::semi_join(paired_mice_ct, by = c("SampleID", "Cohort")) %>%
    dplyr::filter(.data$region_group %in% c("ROI", "nonROI")) %>%
    dplyr::mutate(
      SampleID = factor(.data$SampleID),
      roi_effect = factor(
        ifelse(.data$region_group == "ROI", paste0("ROI_", as.character(.data$Cohort)), "base"),
        levels = c("base", paste0("ROI_", cohorts_paired_ct))
      )
    )
  
  if (length(cohorts_paired_ct) > 0 && nrow(paired_dat_ct) > 0) {
    f1_contrasts_ct <- stats::setNames(
      lapply(cohorts_paired_ct, function(ch) {
        list(
          weights = stats::setNames(1, paste0("roi_effectROI_", ch)),
          family = "F1_ROI_vs_nonROI"
        )
      }),
      paste0(cohorts_paired_ct, "_ROI_vs_nonROI")
    )
    fitA <- stats::glm(
      count ~ SampleID + roi_effect,
      offset = log(area),
      family = stats::quasipoisson(),
      data = paired_dat_ct
    )
    all_results[[paste0(ct, "_A")]] <- run_contrasts(fitA, f1_contrasts_ct, ct)
  }
  
  roi_vs_nt_ct <- dat_ct %>%
    dplyr::filter(.data$region_group %in% c("NT", "ROI")) %>%
    dplyr::mutate(
      cell = ifelse(.data$region_group == "NT", "NT", paste0(as.character(.data$Cohort), "_ROI"))
    )
  cohorts_roi_ct <- roi_vs_nt_ct %>%
    dplyr::filter(.data$region_group == "ROI") %>%
    dplyr::pull(.data$Cohort) %>%
    as.character() %>%
    unique()
  cohorts_roi_ct <- f2_order[f2_order %in% cohorts_roi_ct]
  cell_levels_ct <- c("NT", paste0(cohorts_roi_ct, "_ROI"))
  roi_vs_nt_ct <- roi_vs_nt_ct %>%
    dplyr::mutate(cell = factor(.data$cell, levels = cell_levels_ct))
  
  if (length(cohorts_roi_ct) > 0 && nrow(roi_vs_nt_ct) > 0) {
    f2_contrasts_ct <- stats::setNames(
      lapply(cohorts_roi_ct, function(ch) {
        list(
          weights = c(
            stats::setNames(1, paste0("cell", ch, "_ROI")),
            stats::setNames(-1, "cellNT")
          ),
          family = "F2_ROI_vs_NT"
        )
      }),
      paste0(cohorts_roi_ct, "_ROI_vs_NT")
    )
    fitB <- stats::glm(
      count ~ 0 + cell,
      offset = log(area),
      family = stats::quasipoisson(),
      data = roi_vs_nt_ct
    )
    all_results[[paste0(ct, "_B")]] <- run_contrasts(fitB, f2_contrasts_ct, ct)

    # F3: time-matched BCMA ROI versus KLH ROI
    f3_pairs_ct <- lapply(timepoints, function(tp) {
      klh <- paste0(tp, "_KLH")
      bcma <- paste0(tp, "_BCMA")
      if (klh %in% cohorts_roi_ct && bcma %in% cohorts_roi_ct) {
        list(tp = tp, klh = klh, bcma = bcma)
      } else {
        NULL
      }
    })
    f3_pairs_ct <- f3_pairs_ct[!vapply(f3_pairs_ct, is.null, logical(1))]
    if (length(f3_pairs_ct) > 0) {
      f3_contrasts_ct <- stats::setNames(
        lapply(f3_pairs_ct, function(pr) {
          list(
            weights = c(
              stats::setNames(1, paste0("cell", pr$bcma, "_ROI")),
              stats::setNames(-1, paste0("cell", pr$klh, "_ROI"))
            ),
            family = "F3_ROI_BCMA_vs_KLH"
          )
        }),
        vapply(f3_pairs_ct, function(pr) paste0(pr$tp, "_BCMA_vs_KLH_ROI"), character(1))
      )
      all_results[[paste0(ct, "_C")]] <- run_contrasts(fitB, f3_contrasts_ct, ct)
    }

    # F4: within-treatment ROI timepoint comparisons
    f4_tp_pairs <- list(
      list(later = "Day_6", earlier = "Day_3"),
      list(later = "Day_24", earlier = "Day_6"),
      list(later = "Day_24", earlier = "Day_3")
    )
    f4_specs_ct <- list()
    for (trt in c("BCMA", "KLH")) {
      for (pr in f4_tp_pairs) {
        later_ch <- paste0(pr$later, "_", trt)
        earlier_ch <- paste0(pr$earlier, "_", trt)
        if (later_ch %in% cohorts_roi_ct && earlier_ch %in% cohorts_roi_ct) {
          nm <- paste0(pr$later, "_vs_", pr$earlier, "_", trt, "_ROI")
          f4_specs_ct[[nm]] <- list(
            weights = c(
              stats::setNames(1, paste0("cell", later_ch, "_ROI")),
              stats::setNames(-1, paste0("cell", earlier_ch, "_ROI"))
            ),
            family = "F4_ROI_time_within_trt"
          )
        }
      }
    }
    if (length(f4_specs_ct) > 0) {
      all_results[[paste0(ct, "_D")]] <- run_contrasts(fitB, f4_specs_ct, ct)
    }
  }
}

all_results <- all_results[!vapply(all_results, is.null, logical(1))]
if (!length(all_results)) {
  stop("No estimable contrasts were produced for the cell-type tests.")
}
contrasts_celltype <- dplyr::bind_rows(all_results) %>%
  dplyr::group_by(.data$contrast) %>%
  dplyr::mutate(FDR = stats::p.adjust(.data$PValue, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    stars = sig_star(.data$FDR),
    family = factor(
      .data$family,
      levels = c(
        "F1_ROI_vs_nonROI",
        "F2_ROI_vs_NT",
        "F3_ROI_BCMA_vs_KLH",
        "F4_ROI_time_within_trt"
      )
    )
  ) %>%
  dplyr::arrange(.data$family, .data$contrast, .data$cell_type)
write_table_csv(contrasts_celltype, "contrasts_celltype_quasipoisson_roi_level.csv")
message("Wrote contrasts: ", nrow(contrasts_celltype))
message("Significant at FDR < 0.05: ", sum(contrasts_celltype$FDR < 0.05, na.rm = TRUE))

celltype_forest_labels <- c(
  "Vessel" = "EC - Sinusoidal",
  "Arteriolar" = "EC - Arteriolar",
  "Arterial_vessel" = "EC - Arterial",
  "Mac_stroma" = "Cxcl12+ Monocyte",
  "Lepr_MSC" = "Lepr+ MSC",
  "Lepr_MSC_Col12a1" = "Col12a1+ Lepr+ MSC",
  'Cd8_High' = 'Cd8_High'
)
selected_celltypes <- unname(as.character(celltype_forest_labels))

## F1 forest plot: paired ROI vs nonROI across all cell types
f1_contrast_levels <- c(
  "Day_3_KLH_ROI_vs_nonROI",
  "Day_6_KLH_ROI_vs_nonROI",
  "Day_24_KLH_ROI_vs_nonROI",
  "Day_3_BCMA_ROI_vs_nonROI",
  "Day_6_BCMA_ROI_vs_nonROI",
  "Day_24_BCMA_ROI_vs_nonROI"
)
f1_pretty_labels <- c(
  "Day_3_KLH_ROI_vs_nonROI" = "KLH Day 3",
  "Day_6_KLH_ROI_vs_nonROI" = "KLH Day 6",
  "Day_24_KLH_ROI_vs_nonROI" = "KLH Day 24",
  "Day_3_BCMA_ROI_vs_nonROI" = "BCMA Day 3",
  "Day_6_BCMA_ROI_vs_nonROI" = "BCMA Day 6",
  "Day_24_BCMA_ROI_vs_nonROI" = "BCMA Day 24"
)
f1_forest_df <- contrasts_celltype %>%
  dplyr::filter(as.character(.data$family) == "F1_ROI_vs_nonROI") %>%
  dplyr::mutate(
    contrast = factor(as.character(.data$contrast), levels = f1_contrast_levels),
    cell_type_disp = dplyr::recode(as.character(.data$cell_type), !!!celltype_forest_labels),
    logfc_dir = dplyr::case_when(
      is.na(.data$log2FC) ~ "NA",
      .data$log2FC > 0 ~ "Positive",
      .data$log2FC < 0 ~ "Negative",
      TRUE ~ "NA"
    )
  ) %>%
  dplyr::arrange(.data$contrast, .data$cell_type_disp)
celltype_order <- c(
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
)

f1_forest_df <- f1_forest_df %>%
  dplyr::mutate(
    cell_type_disp = factor(
      .data$cell_type_disp,
      levels = rev(celltype_order)
    )
  )

p_f1_forest <- ggplot(f1_forest_df, aes(x = log2FC, y = cell_type_disp, colour = logfc_dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha=0.8,colour = "grey55", linewidth = 0.3) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high), linewidth = 0.45) +
  geom_point(size = 1.5, alpha=0.8) +
  geom_text(
    data = f1_forest_df %>% dplyr::filter(.data$stars != ""),
    aes(label = stars),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ contrast,
    ncol = 5,
    axes='all',
    axis.labels = 'all_x',
    scales = "free_x",
    labeller = ggplot2::labeller(contrast = f1_pretty_labels)
  ) +
  scale_colour_manual(
    values = c("Positive" = "#b2182b", "Negative" = "#2166ac", "NA" = "grey55"),
    breaks = c("Positive", "Negative", "NA"),
    name = "log2FC direction"
  ) +
  labs(
    x = expression(log[2] * " fold change (ROI vs nonROI)"),
    y = "Cell type",
    title = "F1 contrasts: paired ROI vs nonROI (quasi-Poisson, ROI-level units)",
    subtitle = "Each ROI is a model unit; SampleID blocks within-mouse pairing. Points are estimates; lines are 95% CI. BH-FDR across cell types within each contrast."
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

save_plot_pdf(
  p_f1_forest,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.F1_roi_vs_nonroi_forest.pdf",
  width = 8,
  height = 5
)
selected_celltypes <- as.character(celltype_forest_labels)
f1_forest_df_selected <- f1_forest_df %>%
  dplyr::filter(.data$cell_type_disp %in% selected_celltypes)
p_f1_forest_selected <- ggplot(f1_forest_df_selected, aes(x = log2FC, y = cell_type_disp, colour = logfc_dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.8, colour = "grey55", linewidth = 0.3) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high), linewidth = 0.45) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_text(
    data = f1_forest_df_selected %>% dplyr::filter(.data$stars != ""),
    aes(label = stars),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ contrast,
    ncol = 5,
    axes = "all",
    axis.labels = "all_x",
    scales = "free_x",
    labeller = ggplot2::labeller(contrast = f1_pretty_labels)
  ) +
  scale_colour_manual(
    values = c("Positive" = "#b2182b", "Negative" = "#2166ac", "NA" = "grey55"),
    breaks = c("Positive", "Negative", "NA"),
    name = "log2FC direction"
  ) +
  labs(
    x = expression(log[2] * " fold change (ROI vs nonROI)"),
    y = "Cell type",
    title = "F1 contrasts: paired ROI vs nonROI (selected cell types, ROI-level units)",
    subtitle = "Each ROI is a model unit; SampleID blocks within-mouse pairing. Points are estimates; lines are 95% CI. BH-FDR across cell types within each contrast."
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

save_plot_pdf(
  p_f1_forest_selected,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.F1_roi_vs_nonroi_forest_selected.pdf",
  width = 5,
  height = 3
)



## F2 forest plot: ROI cohort vs NT across all cell types
f2_contrast_levels <- paste0(f2_order, "_ROI_vs_NT")
f2_pretty_labels <- c(
  "Day_3_KLH_ROI_vs_NT"   = "KLH Day 3",
  "Day_3_BCMA_ROI_vs_NT"  = "BCMA Day 3",
  "Day_6_KLH_ROI_vs_NT"   = "KLH Day 6",
  "Day_6_BCMA_ROI_vs_NT"  = "BCMA Day 6",
  "Day_24_KLH_ROI_vs_NT"  = "KLH Day 24",
  "Day_24_BCMA_ROI_vs_NT" = "BCMA Day 24"
)
f2_forest_df <- contrasts_celltype %>%
  dplyr::filter(as.character(.data$family) == "F2_ROI_vs_NT") %>%
  dplyr::mutate(
    contrast = factor(as.character(.data$contrast), levels = f2_contrast_levels),
    cell_type_disp = dplyr::recode(as.character(.data$cell_type), !!!celltype_forest_labels),
    logfc_dir = dplyr::case_when(
      is.na(.data$log2FC) ~ "NA",
      .data$log2FC > 0 ~ "Positive",
      .data$log2FC < 0 ~ "Negative",
      TRUE ~ "NA"
    )
  ) %>%
  dplyr::arrange(.data$contrast, .data$cell_type_disp)


f2_forest_df <- f2_forest_df %>%
  dplyr::mutate(
    cell_type_disp = factor(
      .data$cell_type_disp,
      levels = rev(celltype_order)
    ),
    contrast = factor(contrast,levels=c("Day_3_KLH_ROI_vs_NT",  
                                        "Day_6_KLH_ROI_vs_NT" , 
                                        'Day_24_KLH_ROI_vs_NT',
                                        "Day_3_BCMA_ROI_vs_NT" ,
                                        "Day_6_BCMA_ROI_vs_NT" ,
                                        "Day_24_BCMA_ROI_vs_NT"))
  )

p_f2_forest <- ggplot(f2_forest_df, aes(x = log2FC, y = cell_type_disp, colour = logfc_dir)) +
  geom_vline(xintercept = 0, linetype = "dashed", 
             colour = "grey55", linewidth = 0.3,alpha=0.8) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high), linewidth = 0.45) +
  geom_point(size = 1.5,alpha=0.8) +
  geom_text(
    data = f2_forest_df %>% dplyr::filter(.data$stars != ""),
    aes(label = stars),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ contrast,
    ncol = 3,
    axes='all',
    axis.labels = 'all_x',
    labeller = ggplot2::labeller(contrast = f2_pretty_labels)
  ) +
  scale_colour_manual(
    values = c("Positive" = "#b2182b", "Negative" = "#2166ac", "NA" = "grey55"),
    breaks = c("Positive", "Negative", "NA"),
    name = "log2FC direction"
  ) +
  labs(
    x = expression(log[2] * " fold change (ROI vs NT)"),
    y = "Cell type",
    title = "F2 contrasts: ROI cohort vs NT (quasi-Poisson, ROI-level units)",
    subtitle = "Each ROI is a model unit (mice with more ROIs contribute more observations). Points are estimates; lines are 95% CI. BH-FDR across cell types within each contrast."
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

save_plot_pdf(
  p_f2_forest,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.F2_roi_vs_nt_forest.pdf",
  width = 8,
  height = 6
)

f2_forest_df_selected <- f2_forest_df %>%
  dplyr::filter(.data$cell_type_disp %in% selected_celltypes)
p_f2_forest_selected <- ggplot(f2_forest_df_selected, aes(x = log2FC, y = cell_type_disp, colour = logfc_dir)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "grey55", linewidth = 0.3, alpha = 0.8) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high), linewidth = 0.45) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_text(
    data = f2_forest_df_selected %>% dplyr::filter(.data$stars != ""),
    aes(label = stars),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ contrast,
    ncol = 3,
    axes = "all",
    axis.labels = "all_x",
    labeller = ggplot2::labeller(contrast = f2_pretty_labels)
  ) +
  scale_colour_manual(
    values = c("Positive" = "#b2182b", "Negative" = "#2166ac", "NA" = "grey55"),
    breaks = c("Positive", "Negative", "NA"),
    name = "log2FC direction"
  ) +
  labs(
    x = expression(log[2] * " fold change (ROI vs NT)"),
    y = "Cell type",
    title = "F2 contrasts: ROI cohort vs NT (selected cell types, ROI-level units)",
    subtitle = "Each ROI is a model unit (mice with more ROIs contribute more observations). Points are estimates; lines are 95% CI. BH-FDR across cell types within each contrast."
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

save_plot_pdf(
  p_f2_forest_selected,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.F2_roi_vs_nt_forest_selected.pdf",
  width = 5,
  height = 4
)

## F3 forest plot: time-matched BCMA ROI vs KLH ROI across all cell types
f3_contrast_levels <- paste0(timepoints, "_BCMA_vs_KLH_ROI")
f3_pretty_labels <- c(
  "Day_3_BCMA_vs_KLH_ROI"  = "Day 3",
  "Day_6_BCMA_vs_KLH_ROI"  = "Day 6",
  "Day_24_BCMA_vs_KLH_ROI" = "Day 24"
)
f3_forest_df <- contrasts_celltype %>%
  dplyr::filter(as.character(.data$family) == "F3_ROI_BCMA_vs_KLH") %>%
  dplyr::mutate(
    contrast = factor(as.character(.data$contrast), levels = f3_contrast_levels),
    cell_type_disp = dplyr::recode(as.character(.data$cell_type), !!!celltype_forest_labels),
    logfc_dir = dplyr::case_when(
      is.na(.data$log2FC) ~ "NA",
      .data$log2FC > 0 ~ "Positive",
      .data$log2FC < 0 ~ "Negative",
      TRUE ~ "NA"
    ),
    cell_type_disp = factor(.data$cell_type_disp, levels = rev(celltype_order))
  ) %>%
  dplyr::arrange(.data$contrast, .data$cell_type_disp)

p_f3_forest <- ggplot(f3_forest_df, aes(x = log2FC, y = cell_type_disp, colour = logfc_dir)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.3,
    alpha = 0.8
  ) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high), linewidth = 0.45) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_text(
    data = f3_forest_df %>% dplyr::filter(.data$stars != ""),
    aes(label = stars),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ contrast,
    ncol = 3,
    axes = "all",
    axis.labels = "all_x",
    labeller = ggplot2::labeller(contrast = f3_pretty_labels)
  ) +
  scale_colour_manual(
    values = c("Positive" = "#b2182b", "Negative" = "#2166ac", "NA" = "grey55"),
    breaks = c("Positive", "Negative", "NA"),
    name = "log2FC direction"
  ) +
  labs(
    x = expression(log[2] * " fold change (BCMA ROI vs KLH ROI)"),
    y = "Cell type",
    title = "F3 contrasts: time-matched BCMA ROI vs KLH ROI (quasi-Poisson, ROI-level units)",
    subtitle = "Positive log2FC: higher density in BCMA ROI than in time-matched KLH ROI. Points are estimates; lines are 95% CI. BH-FDR across cell types within each contrast."
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

save_plot_pdf(
  p_f3_forest,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.F3_roi_bcma_vs_klh_forest.pdf",
  width = 8,
  height = 6
)

f3_forest_df_selected <- f3_forest_df %>%
  dplyr::filter(.data$cell_type_disp %in% selected_celltypes)
p_f3_forest_selected <- ggplot(
  f3_forest_df_selected,
  aes(x = log2FC, y = cell_type_disp, colour = logfc_dir)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.3,
    alpha = 0.8
  ) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high), linewidth = 0.45) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_text(
    data = f3_forest_df_selected %>% dplyr::filter(.data$stars != ""),
    aes(label = stars),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ contrast,
    ncol = 3,
    axes = "all",
    axis.labels = "all_x",
    labeller = ggplot2::labeller(contrast = f3_pretty_labels)
  ) +
  scale_colour_manual(
    values = c("Positive" = "#b2182b", "Negative" = "#2166ac", "NA" = "grey55"),
    breaks = c("Positive", "Negative", "NA"),
    name = "log2FC direction"
  ) +
  labs(
    x = expression(log[2] * " fold change (BCMA ROI vs KLH ROI)"),
    y = "Cell type",
    title = "F3 contrasts: time-matched BCMA ROI vs KLH ROI (selected cell types, ROI-level units)",
    subtitle = "Positive log2FC: higher density in BCMA ROI than in time-matched KLH ROI. Points are estimates; lines are 95% CI. BH-FDR across cell types within each contrast."
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

save_plot_pdf(
  p_f3_forest_selected,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.F3_roi_bcma_vs_klh_forest_selected.pdf",
  width = 5,
  height = 4
)

## F4 forest plot: within-treatment ROI timepoint comparisons
f4_contrast_levels <- c(
  "Day_6_vs_Day_3_BCMA_ROI",
  "Day_24_vs_Day_6_BCMA_ROI",
  "Day_24_vs_Day_3_BCMA_ROI",
  "Day_6_vs_Day_3_KLH_ROI",
  "Day_24_vs_Day_6_KLH_ROI",
  "Day_24_vs_Day_3_KLH_ROI"
)
f4_pretty_labels <- c(
  "Day_6_vs_Day_3_BCMA_ROI"  = "BCMA Day 6 vs 3",
  "Day_24_vs_Day_6_BCMA_ROI" = "BCMA Day 24 vs 7",
  "Day_24_vs_Day_3_BCMA_ROI" = "BCMA Day 24 vs 3",
  "Day_6_vs_Day_3_KLH_ROI"   = "KLH Day 6 vs 3",
  "Day_24_vs_Day_6_KLH_ROI"  = "KLH Day 24 vs 7",
  "Day_24_vs_Day_3_KLH_ROI"  = "KLH Day 24 vs 3"
)
f4_forest_df <- contrasts_celltype %>%
  dplyr::filter(as.character(.data$family) == "F4_ROI_time_within_trt") %>%
  dplyr::mutate(
    contrast = factor(as.character(.data$contrast), levels = f4_contrast_levels),
    cell_type_disp = dplyr::recode(as.character(.data$cell_type), !!!celltype_forest_labels),
    logfc_dir = dplyr::case_when(
      is.na(.data$log2FC) ~ "NA",
      .data$log2FC > 0 ~ "Positive",
      .data$log2FC < 0 ~ "Negative",
      TRUE ~ "NA"
    ),
    cell_type_disp = factor(.data$cell_type_disp, levels = rev(celltype_order))
  ) %>%
  dplyr::arrange(.data$contrast, .data$cell_type_disp)

p_f4_forest <- ggplot(f4_forest_df, aes(x = log2FC, y = cell_type_disp, colour = logfc_dir)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.3,
    alpha = 0.8
  ) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high), linewidth = 0.45) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_text(
    data = f4_forest_df %>% dplyr::filter(.data$stars != ""),
    aes(label = stars),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ contrast,
    ncol = 3,
    axes = "all",
    axis.labels = "all_x",
    labeller = ggplot2::labeller(contrast = f4_pretty_labels)
  ) +
  scale_colour_manual(
    values = c("Positive" = "#b2182b", "Negative" = "#2166ac", "NA" = "grey55"),
    breaks = c("Positive", "Negative", "NA"),
    name = "log2FC direction"
  ) +
  labs(
    x = expression(log[2] * " fold change (later ROI vs earlier ROI)"),
    y = "Cell type",
    title = "F4 contrasts: within-treatment ROI timepoint comparisons (quasi-Poisson, ROI-level units)",
    subtitle = "Positive log2FC: higher density at the later timepoint. Points are estimates; lines are 95% CI. BH-FDR across cell types within each contrast."
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

save_plot_pdf(
  p_f4_forest,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.F4_roi_time_within_trt_forest.pdf",
  width = 8,
  height = 6
)

f4_forest_df_selected <- f4_forest_df %>%
  dplyr::filter(.data$cell_type_disp %in% selected_celltypes)
p_f4_forest_selected <- ggplot(
  f4_forest_df_selected,
  aes(x = log2FC, y = cell_type_disp, colour = logfc_dir)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.3,
    alpha = 0.8
  ) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high), linewidth = 0.45) +
  geom_point(size = 1.5, alpha = 0.8) +
  geom_text(
    data = f4_forest_df_selected %>% dplyr::filter(.data$stars != ""),
    aes(label = stars),
    colour = "black",
    size = 5,
    show.legend = FALSE
  ) +
  facet_wrap(
    ~ contrast,
    ncol = 3,
    axes = "all",
    axis.labels = "all_x",
    labeller = ggplot2::labeller(contrast = f4_pretty_labels)
  ) +
  scale_colour_manual(
    values = c("Positive" = "#b2182b", "Negative" = "#2166ac", "NA" = "grey55"),
    breaks = c("Positive", "Negative", "NA"),
    name = "log2FC direction"
  ) +
  labs(
    x = expression(log[2] * " fold change (later ROI vs earlier ROI)"),
    y = "Cell type",
    title = "F4 contrasts: within-treatment ROI timepoint comparisons (selected cell types, ROI-level units)",
    subtitle = "Positive log2FC: higher density at the later timepoint. Points are estimates; lines are 95% CI. BH-FDR across cell types within each contrast."
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    legend.position = "bottom"
  )

save_plot_pdf(
  p_f4_forest_selected,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.F4_roi_time_within_trt_forest_selected.pdf",
  width = 5,
  height = 4
)


# Forest plots are written in both full and selected-celltype versions.


plot_df_roi_nonroi <- plot_df_roi_nonroi_raw
# Relabel y-axis from per-hex to per-mm2 without changing plotted values.
# 40 um bin
scale_to_mm2 <- function(x) round(x * 1e6 / 1385.6, 0)
# Define your target break values
target_breaks <- c(100, 500, 1000, 1500, 2000,3000,4000,5000,6000,7000,8000,9000, 10000,11000)
target_breaks <- target_breaks * 1385.6 * 1e-6
scale_to_mm2 <- function(x) round(x * 1e6 / 1385.6, 0)
plot_df_roi_nonroi$mean_n_cells <- scale_to_mm2(plot_df_roi_nonroi$mean_n_cells)
## Cor. Plasma cells versus Lepr_MSC_Col12a1
p_plasma_vs_col12a1 <- plot_df_roi_nonroi %>%
  filter(cell_type %in% c("Lepr_MSC_Col12a1", "Plasma cells")) %>%
  filter(hex_region_plot != "nonROI") %>%
  select(!(n_cells)) %>%
  tidyr::pivot_wider(names_from = cell_type, values_from = mean_n_cells) %>%
  ggplot() +
  geom_point(mapping = aes(x = Lepr_MSC_Col12a1, y = `Plasma cells`)) +
  facet_wrap(. ~ Cohort)
save_plot_pdf(
  p_plasma_vs_col12a1,
  "plasma_vs_lepr_msc_col12a1_by_cohort.pdf",
  width = 12,
  height = 4
)

plot_df_roi_nonroi <- plot_df_roi_nonroi %>% 
  mutate(cell_type= dplyr::recode(as.character(.data$cell_type), !!!celltype_forest_labels))


p_variant_2 <- build_grouped_roi_nonroi_plot(
  dat = plot_df_roi_nonroi,
  x_levels = cohort_levels_alt,
  title_txt = ""
)
# Per-panel y scale: cap just above the data on a multiple-of-10 grid, then
# place evenly spaced ticks from 0 to that cap. Number of ticks can vary.
nice_y_scale <- function(ymax, target_intervals = 4) {
  if (!is.finite(ymax) || ymax <= 0) {
    return(list(top = 10, step = 10, breaks = c(0, 10)))
  }
  steps <- as.numeric(outer(c(1, 2, 5), 10^seq(1, 6)))
  tops <- ceiling(ymax / steps) * steps
  n_int <- tops / steps
  waste <- (tops - ymax) / ymax
  keep <- n_int >= 3 & n_int <= 6
  if (!any(keep)) keep <- n_int >= 2 & n_int <= 7
  if (!any(keep)) keep <- rep(TRUE, length(steps))
  i <- which(keep)
  i <- i[order(waste[i], abs(n_int[i] - target_intervals))[1]]
  top <- tops[i]
  step <- steps[i]
  list(top = top, step = step, breaks = seq(0, top, by = step))
}
# ggplot applies limits() first, then breaks(new_limits). Recover an even
# multiple-of-10 step that divides the already-chosen cap.
step_dividing_cap <- function(top, target_intervals = 4) {
  if (!is.finite(top) || top <= 0) return(10)
  candidates <- as.numeric(outer(c(1, 2, 5), 10^seq(1, 6)))
  divides <- abs(top / candidates - round(top / candidates)) < 1e-8
  ok <- candidates[divides]
  n_int <- top / ok
  ok <- ok[n_int >= 2 & n_int <= 7]
  if (!length(ok)) return(max(top, 10))
  ok[which.min(abs((top / ok) - target_intervals))]
}
facet_breaks_even <- function(lims) {
  top <- max(lims, na.rm = TRUE)
  if (!is.finite(top) || top <= 0) return(c(0, 10))
  sc <- nice_y_scale(top)
  if (abs(sc$top - top) < 1e-8) return(sc$breaks)
  seq(0, top, by = step_dividing_cap(top))
}

# geom_blank pushes each free-y panel to a nice cap just above the highest
# Tukey whisker (not the hidden outliers). ggplot2 4.x does not honor
# per-panel limits functions.
dummy_y <- prep_roi_plot_df(plot_df_roi_nonroi, cohort_levels_alt) %>%
  dplyr::group_by(.data$cell_type, .data$Cohort, .data$region_group) %>%
  dplyr::summarise(tukey_box_stats(.data$mean_n_cells), .groups = "drop") %>%
  dplyr::group_by(.data$cell_type) %>%
  dplyr::summarise(
    mean_n_cells = nice_y_scale(max(.data$ymax, na.rm = TRUE))$top,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    Cohort = factor(cohort_levels_alt[[1]], levels = cohort_levels_alt),
    hex_region_plot = "ROI",
    region_group = factor("NT", levels = c("NT", "nonROI", "ROI"))
  )

p_variant_2_mm2 <- p_variant_2 +
  geom_blank(data = dummy_y, aes(x = Cohort, y = mean_n_cells)) +
  scale_y_continuous(
    limits = c(0, NA),
    breaks = facet_breaks_even,
    expand = expansion(mult = c(.050, 0))
  ) +
  theme(axis.text.x = element_text(hjust = 0.5, vjust = 1)) +
  labs(y = "Mean cells per mm2 (within sample region)")

save_plot_pdf(
  p_variant_2_mm2,
  "hex_celltype_region_level_mean_counts_roi_vs_nonroi_boxplot.variant2_treatment_order_mm2.pdf",
  width = 15,
  height = 10
)

message("Done. Saved ROI-level Variant 2 outputs in:")
for (od in outdirs) message("  ", od)
