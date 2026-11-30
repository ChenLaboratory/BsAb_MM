## ---------------------------------------------------------------------------
## Fig 5h (simplified tests, ROI-level units): F1 ROI vs nonROI, plus ROI vs NT
## after 2026-08-27_fig5h.R
## 1) F1: within-mouse ROI vs nonROI (paired quasi-Poisson). Each ROI is a
##    model unit; SampleID blocks the pairing.
## 2) F2: ROI vs NT baseline -- each timepoint's ROI vs NT, ordered KLH then
##    BCMA within day. Mice with more ROIs contribute more observations.
## Low-plasma ROIs are excluded upstream. Outputs go to a ROI-level folder
## so the earlier mouse-level results are not overwritten.
## ---------------------------------------------------------------------------

.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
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
setwd(proj_root)

out_dir <- file.path(proj_root, "figures", "manuscript", "fig5h_stats_simplify_aug2026_roi_level")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cohort_levels <- c(
  "NT",
  "Day_3_KLH", 
  "Day_6_KLH", 
  "Day_24_KLH",
  "Day_3_BCMA",
  "Day_6_BCMA",
  "Day_24_BCMA"
)
x_labels <- c(
  "NT"     = "NT\n0",
  "Day_3_KLH"   = "-\n3",
  "Day_3_BCMA"  = "+\n3",
  "Day_6_KLH"   = "-\n6",
  "Day_6_BCMA"  = "+\n6",
  "Day_24_KLH"  = "-\n24",
  "Day_24_BCMA" = "+\n24"
)
region_group_colors <- c(NT = "cyan", nonROI = "magenta", ROI = "#009b1c")

timepoints <- c("Day_3", "Day_6", "Day_24")
regions    <- c("ROI", "nonROI")

sig_star <- function(fdr) {
  dplyr::case_when(
    is.na(fdr)   ~ "",
    fdr < 0.001  ~ "***",
    fdr < 0.01   ~ "**",
    fdr < 0.05   ~ "*",
    TRUE         ~ ""
  )
}

## ---------------------------------------------------------------------------
## 1. Load ROI-level units (no mouse-level collapse)
## ---------------------------------------------------------------------------
## hex cluster 4, 13 contains bones; so excl. them
gene_roi_sample_summary <- read.csv(
  file.path(proj_root, "figures", "manuscript", "fig5_h_excl4_13_aug2026.csv")
)
gene_roi_sample_summary <- gene_roi_sample_summary[gene_roi_sample_summary$gene %in%
                                                     c("Podxl",'Col12a1','Stab2','Cxcl12','Lepr'),]
genes_in_csv <- sort(unique(as.character(gene_roi_sample_summary$gene)))
dim(gene_roi_sample_summary)
gene_roi_sample_summary <- gene_roi_sample_summary %>%
  dplyr::mutate(
    Cohort       = factor(as.character(Cohort), levels = cohort_levels),
    region_group = factor(as.character(region_group), levels = c("NT", "nonROI", "ROI")),
    gene         = factor(as.character(gene), levels = genes_in_csv)
  )

## Each input row is already one ROI (or the sample-level nonROI / NT whole).
## NT samples share the label NT_whole, so RoiUnit is SampleID|point_unit.
roi_level <- gene_roi_sample_summary %>%
  dplyr::filter(!is.na(region_group)) %>%
  dplyr::mutate(
    SampleID = as.character(SampleID),
    RoiUnit  = paste(
      as.character(SampleID),
      as.character(dplyr::coalesce(.data$point_unit, .data$isROI_Bin)),
      sep = "|"
    ),
    count = as.numeric(sum_count_expr),
    area  = as.numeric(n_hex),
    ## NT has no ROI/nonROI split, so it gets a single cell name
    cell = ifelse(
      as.character(region_group) == "NT",
      as.character(Cohort),
      paste0(as.character(Cohort), "_", as.character(region_group))
    ),
    log2CP10K = log2(count / area * 1e4)
  )

if (any(!is.finite(roi_level$area) | roi_level$area <= 0)) {
  stop("Non-positive area values detected in ROI-level input.")
}

cell_levels <- c(
  "NT",
  as.vector(t(outer(setdiff(cohort_levels, "NT"), regions, paste, sep = "_")))
)
cell_levels <- cell_levels[cell_levels %in% unique(roi_level$cell)]
roi_level$cell <- factor(roi_level$cell, levels = cell_levels)

## Design / QC table: mice and ROI units in each cell
design_tbl <- roi_level %>%
  dplyr::filter(gene == genes_in_csv[1]) %>%
  dplyr::group_by(Cohort, region_group) %>%
  dplyr::summarise(
    n_mice        = dplyr::n_distinct(SampleID),
    n_roi_units   = dplyr::n_distinct(RoiUnit),
    area_min      = min(area),
    area_max      = max(area),
    .groups = "drop"
  ) %>%
  dplyr::arrange(Cohort, region_group)

message("Design (ROI-level units, not collapsed to mouse):")
print(as.data.frame(design_tbl))

message("\nGenes present in the CSV (", length(genes_in_csv), "): ",
        paste(genes_in_csv, collapse = ", "))

write.csv(as.data.frame(design_tbl),
          file.path(out_dir, "design_table.csv"), row.names = FALSE)
write.csv(as.data.frame(roi_level),
          file.path(out_dir, "roi_level_summary.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
## 2. Fitting engine: quasi-Poisson with a log(area) offset
## ---------------------------------------------------------------------------

## Contrast of a fitted glm, using the quasi-likelihood t reference on the
## residual df (this is what summary.glm does for quasi families).
test_contrast <- function(fit, weights, contrast, family_label, gene) {
  V  <- stats::vcov(fit)
  b  <- stats::coef(fit)
  nm <- rownames(V)
  if (is.null(nm)) nm <- names(b)
  ## a contrast is only estimable if every term it needs survived the fit
  if (!all(names(weights) %in% nm)) return(NULL)
  
  cv <- stats::setNames(numeric(length(nm)), nm)
  cv[names(weights)] <- weights
  
  est <- sum(cv * b[nm])
  se  <- sqrt(drop(t(cv) %*% V %*% cv))
  if (!is.finite(se) || se <= 0) return(NULL)
  
  dfr <- stats::df.residual(fit)
  tt  <- est / se
  data.frame(
    gene         = gene,
    family       = family_label,
    contrast     = contrast,
    log2FC       = est / log(2),
    CI_low       = (est - stats::qt(0.975, dfr) * se) / log(2),
    CI_high      = (est + stats::qt(0.975, dfr) * se) / log(2),
    SE_log2      = se / log(2),
    statistic    = tt,
    df           = dfr,
    PValue       = 2 * stats::pt(-abs(tt), dfr),
    stringsAsFactors = FALSE
  )
}

run_contrasts <- function(fit, contrast_list, gene) {
  res <- lapply(names(contrast_list), function(nm) {
    spec <- contrast_list[[nm]]
    test_contrast(fit, spec$weights, nm, spec$family, gene)
  })
  res <- res[!vapply(res, is.null, logical(1))]
  if (!length(res)) return(NULL)
  do.call(rbind, res)
}

## ---------------------------------------------------------------------------
## 3. Model A -- paired ROI vs nonROI within mouse
## ---------------------------------------------------------------------------

## Only mice that contribute BOTH an ROI and a nonROI unit can inform a paired
## contrast. This drops Day_24_KLH entirely (no nonROI) and BCMA_120LF (no ROI).

paired_mice <- roi_level %>%
  dplyr::filter(region_group %in% c("ROI", "nonROI")) %>%
  dplyr::distinct(SampleID, Cohort, region_group) %>%
  dplyr::count(SampleID, Cohort, name = "n_regions") %>%
  dplyr::filter(n_regions == 2)

cohorts_paired <- as.character(sort(unique(paired_mice$Cohort)))
cohorts_paired <- cohort_levels[cohort_levels %in% cohorts_paired]

message("\nPaired (within-mouse) analysis uses ", nrow(paired_mice),
        " mice across cohorts: ", paste(cohorts_paired, collapse = ", "))
message("Excluded from the paired contrast: ",
        paste(setdiff(setdiff(cohort_levels, "NT"), cohorts_paired),
              collapse = ", "), " (no nonROI region)")

paired_dat <- roi_level %>%
  dplyr::semi_join(paired_mice, by = c("SampleID", "Cohort")) %>%
  dplyr::mutate(
    SampleID   = factor(SampleID),
    roi_effect = factor(
      ifelse(region_group == "ROI", paste0("ROI_", as.character(Cohort)), "base"),
      levels = c("base", paste0("ROI_", cohorts_paired))
    )
  )

## Family 1: the within-mouse log2(ROI / nonROI) ratio is the coefficient itself
f1_contrasts <- stats::setNames(
  lapply(cohorts_paired, function(ch) {
    list(weights = stats::setNames(1, paste0("roi_effectROI_", ch)),
         family  = "F1_ROI_vs_nonROI")
  }),
  paste0(cohorts_paired, "_ROI_vs_nonROI")
)

modelA_contrasts <- f1_contrasts

fit_model_A <- function(gene_df) {
  stats::glm(
    count ~ SampleID + roi_effect,
    offset = log(area),
    family = stats::quasipoisson(),
    data   = gene_df
  )
}

## ---------------------------------------------------------------------------
## 4. Model B -- each cohort's ROI vs NT baseline
## ---------------------------------------------------------------------------
## ROI-level units: NT + ROI. Cell-means coding so ROI vs NT is a simple
## contrast of coefficients. Order within F2: Day 3/6/24, KLH then BCMA.

roi_vs_nt <- roi_level %>%
  dplyr::filter(region_group %in% c("NT", "ROI")) %>%
  dplyr::mutate(cell = droplevels(cell))

cohorts_roi <- roi_level %>%
  dplyr::filter(region_group == "ROI") %>%
  dplyr::pull(Cohort) %>%
  as.character() %>%
  unique()
## Per timepoint: KLH then BCMA (not all-KLH then all-BCMA)
f2_order <- as.vector(t(outer(timepoints, c("KLH", "BCMA"), paste, sep = "_")))
cohorts_roi <- f2_order[f2_order %in% cohorts_roi]

message("\nROI vs NT analysis uses ROI cohorts: ",
        paste(cohorts_roi, collapse = ", "))

## F2: each ROI cohort vs NT (KLH then BCMA within day via cohorts_roi order)
f2_roi_vs_nt <- stats::setNames(
  lapply(cohorts_roi, function(ch) {
    list(
      weights = stats::setNames(
        c(1, -1),
        c(paste0("cell", ch, "_ROI"), "cellNT")
      ),
      family = "F2_ROI_vs_NT"
    )
  }),
  paste0(cohorts_roi, "_ROI_vs_NT")
)

modelB_contrasts <- f2_roi_vs_nt

fit_model_B_roi <- function(gene_df) {
  stats::glm(
    count ~ 0 + cell,
    offset = log(area),
    family = stats::quasipoisson(),
    data   = gene_df
  )
}

## Cell means for plotting (ROI / nonROI / NT)
make_region_dat <- function(region) {
  roi_level %>%
    dplyr::filter(region_group == region | region_group == "NT") %>%
    dplyr::mutate(cell = droplevels(cell))
}

fit_cell_means <- function(gene_df) {
  stats::glm(
    count ~ 0 + cell,
    offset = log(area),
    family = stats::quasipoisson(),
    data   = gene_df
  )
}

## ---------------------------------------------------------------------------
## 5. Run models over every gene and collect contrasts
## ---------------------------------------------------------------------------

all_results <- list()
cell_means  <- list()

for (g in genes_in_csv) {
  ## Model A: paired F1
  dfA <- paired_dat %>% dplyr::filter(gene == g) %>% dplyr::mutate(SampleID = droplevels(SampleID))
  fitA <- fit_model_A(dfA)
  all_results[[paste0(g, "_A")]] <- run_contrasts(fitA, modelA_contrasts, g)
  
  ## Model B: ROI vs NT
  dfB <- roi_vs_nt %>%
    dplyr::filter(gene == g) %>%
    dplyr::mutate(cell = droplevels(cell))
  fitB <- fit_model_B_roi(dfB)
  all_results[[paste0(g, "_B_ROI")]] <- run_contrasts(fitB, modelB_contrasts, g)
  
  ## Marginal means for the paired-dot crossbars (descriptive)
  for (region in regions) {
    dfM <- make_region_dat(region) %>% dplyr::filter(gene == g)
    fitM <- fit_cell_means(dfM)
    bM <- stats::coef(fitM)
    seM <- sqrt(diag(stats::vcov(fitM)))
    dfr <- stats::df.residual(fitM)
    keep <- !is.na(bM)
    cell_means[[paste0(g, "_", region)]] <- data.frame(
      gene     = g,
      cell     = sub("^cell", "", names(bM)[keep]),
      emm      = (bM[keep] + log(1e4)) / log(2),
      emm_low  = (bM[keep] - stats::qt(0.975, dfr) * seM[keep] + log(1e4)) / log(2),
      emm_high = (bM[keep] + stats::qt(0.975, dfr) * seM[keep] + log(1e4)) / log(2),
      stringsAsFactors = FALSE
    )
  }
}

contrasts_area <- dplyr::bind_rows(all_results)

## FDR across genes within each contrast
contrasts_area <- contrasts_area %>%
  dplyr::group_by(contrast) %>%
  dplyr::mutate(FDR = stats::p.adjust(PValue, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    stars = sig_star(FDR),
    gene  = factor(gene, levels = genes_in_csv),
    family = factor(family, levels = c(
      "F1_ROI_vs_nonROI", "F2_ROI_vs_NT"
    ))
  ) %>%
  dplyr::arrange(family, contrast, gene)

write.csv(as.data.frame(contrasts_area),
          file.path(out_dir, "contrasts_area.csv"), row.names = FALSE)

message("\nWrote ", nrow(contrasts_area), " contrast rows to contrasts_area.csv")
message("Families: ", paste(unique(as.character(contrasts_area$family)), collapse = ", "))
message("Significant at FDR < 0.05: ", sum(contrasts_area$FDR < 0.05, na.rm = TRUE))

cell_means_df <- dplyr::bind_rows(cell_means) %>%
  dplyr::distinct(gene, cell, .keep_all = TRUE)

## ---------------------------------------------------------------------------
## 6. Panel 1 -- paired ROI-level dot / line plot
## ---------------------------------------------------------------------------
## Every point is one ROI (or the sample-level nonROI / NT whole). A grey line
## joins regions of the same mouse so the paired structure that Model A uses
## is visible. Crossbars are the model's marginal means.

x_pos <- stats::setNames(seq_along(cohort_levels), cohort_levels)
region_offset <- c(NT = 0, nonROI = -0.18, ROI = 0.18)

panel1_pts <- roi_level %>%
  dplyr::filter(is.finite(log2CP10K)) %>%
  dplyr::mutate(
    x = x_pos[as.character(Cohort)] + region_offset[as.character(region_group)]
  )

panel1_emm <- cell_means_df %>%
  dplyr::left_join(
    roi_level %>% dplyr::distinct(cell, Cohort, region_group) %>%
      dplyr::mutate(cell = as.character(cell)),
    by = "cell"
  ) %>%
  dplyr::filter(!is.na(Cohort)) %>%
  dplyr::mutate(
    x = x_pos[as.character(Cohort)] + region_offset[as.character(region_group)],
    gene = factor(gene, levels = genes_in_csv)
  )

nt_ref <- roi_level %>%
  dplyr::filter(region_group == "NT", is.finite(log2CP10K)) %>%
  dplyr::group_by(gene) %>%
  dplyr::summarise(nt_mean = mean(log2CP10K), .groups = "drop")

roi_level_paired_dots <- ggplot(panel1_pts, aes(x = x, y = log2CP10K)) +
  geom_hline(data = nt_ref, aes(yintercept = nt_mean),
             linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_line(aes(group = interaction(SampleID, Cohort)),
            colour = "grey65", linewidth = 0.3) +
  geom_point(aes(fill = region_group, size = log(area)),
             shape = 21, colour = "black", stroke = 0.25, alpha = 0.9) +
  facet_wrap(~ gene, scales = "free_y", ncol = 3) +
  scale_x_continuous(breaks = x_pos, labels = x_labels[cohort_levels],
                     expand = expansion(add = 0.45)) +
  ## Snap each free_y panel so the top tick is 10, 16 or 20 (extend the
  ## ladder if a panel ever exceeds 20). expand=0 puts that tick on the
  ## end of the axis line.
  scale_y_continuous(
    breaks = function(x) {
      prefer <- c(10,12,14, 16, 18,20, 26, 30, 36, 40)
      hi <- prefer[prefer >= max(x, na.rm = TRUE)][1]
      if (is.na(hi)) hi <- ceiling(max(x, na.rm = TRUE))
      lo_pref <- prefer[prefer <= min(x, na.rm = TRUE)]
      lo <- if (length(lo_pref)) max(lo_pref) else floor(min(x, na.rm = TRUE))
      br <- prefer[prefer >= lo & prefer <= hi]
      if (!length(br)) br <- c(lo, hi)
      unique(c(lo, br, hi))
    },
    limits = function(x) {
      prefer <- c(10, 12, 14,16, 18,20, 26, 30, 36, 40)
      hi <- prefer[prefer >= max(x, na.rm = TRUE)][1]
      if (is.na(hi)) hi <- ceiling(max(x, na.rm = TRUE))
      lo_pref <- prefer[prefer <= min(x, na.rm = TRUE)]
      lo <- if (length(lo_pref)) max(lo_pref) else floor(min(x, na.rm = TRUE))
      c(lo, hi)
    },
    expand = expansion(mult = 0, add = c(1,0))
  ) +
  scale_fill_manual(values = region_group_colors, name = "Region") +
  scale_size_continuous(range = c(1.2, 4.5), name = expression(ln(hexbins))) +
  labs(
    x = "",
    y = expression(log[2]*"(counts per 10K BM hexbins)"),
    title = "Fig 5h: per-unit-area expression, one point per ROI",
    subtitle = paste0(
      "Lines join ROI and nonROI of the same mouse"
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(size = 9, colour = "black"),
    legend.position = "bottom"
  )
ggsave(file.path(out_dir, "roi_level_paired_dots.pdf"),plot=roi_level_paired_dots,
       width = 8, height = 4)

## Variant with F1 paired ROI vs nonROI FDR brackets
f1_pval_annot <- contrasts_area %>%
  dplyr::filter(as.character(family) == "F1_ROI_vs_nonROI") %>%
  dplyr::mutate(
    Cohort = sub("_ROI_vs_nonROI$", "", as.character(contrast)),
    xmin   = x_pos[Cohort] + region_offset[["nonROI"]],
    xmax   = x_pos[Cohort] + region_offset[["ROI"]],
    ## ggpubr requires group1/group2 even when xmin/xmax are supplied
    group1 = xmin,
    group2 = xmax,
    label  = dplyr::if_else(stars == "", "ns", stars),
    gene   = factor(as.character(gene), levels = genes_in_csv)
  )
y_f1 <- panel1_pts %>%
  dplyr::group_by(gene) %>%
  dplyr::summarise(y.position = max(log2CP10K, na.rm = TRUE) + 0.55, .groups = "drop")
f1_pval_annot <- dplyr::left_join(f1_pval_annot, y_f1, by = "gene")

roi_level_paired_dots_pval <- ggplot(panel1_pts, aes(x = x, y = log2CP10K)) +
  geom_hline(data = nt_ref, aes(yintercept = nt_mean),
             linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_line(aes(group = interaction(SampleID, Cohort)),
            colour = "grey65", linewidth = 0.3) +
  geom_point(aes(fill = region_group, size = log(area)),
             shape = 21, colour = "black", stroke = 0.25, alpha = 0.9) +
  ggpubr::stat_pvalue_manual(
    f1_pval_annot,
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.015,
    size = 3.2,
    bracket.size = 0.3
  ) +
  facet_wrap(~ gene, scales = "free_y", nrow = 1) +
  scale_x_continuous(breaks = x_pos, labels = x_labels[cohort_levels],
                     expand = expansion(add = 0.45)) +
  scale_y_continuous(
    breaks = function(x) {
      prefer <- c(10, 12, 14, 16, 18, 20, 26, 30, 36, 40)
      hi <- prefer[prefer >= max(x, na.rm = TRUE)][1]
      if (is.na(hi)) hi <- ceiling(max(x, na.rm = TRUE))
      lo_pref <- prefer[prefer <= min(x, na.rm = TRUE)]
      lo <- if (length(lo_pref)) max(lo_pref) else floor(min(x, na.rm = TRUE))
      br <- prefer[prefer >= lo & prefer <= hi]
      if (!length(br)) br <- c(lo, hi)
      unique(c(lo, br, hi))
    },
    limits = function(x) {
      prefer <- c(10, 12, 14, 16, 18, 20, 26, 30, 36, 40)
      hi <- prefer[prefer >= max(x, na.rm = TRUE)][1]
      if (is.na(hi)) hi <- ceiling(max(x, na.rm = TRUE))
      lo_pref <- prefer[prefer <= min(x, na.rm = TRUE)]
      lo <- if (length(lo_pref)) max(lo_pref) else floor(min(x, na.rm = TRUE))
      c(lo, hi)
    },
    expand = expansion(mult = c(0, 0.12), add = c(1, 0))
  ) +
  scale_fill_manual(values = region_group_colors, name = "Region") +
  scale_size_continuous(range = c(1.2, 4.5), name = expression(ln(hexbins))) +
  labs(
    x = "",
    y = expression(log[2]*"(counts per 10K BM hexbins)"),
    title = "Fig 5h: per-unit-area expression with paired ROI vs nonROI tests",
    subtitle = paste0(
      "Brackets: Model A quasi-Poisson within-mouse ROI vs nonROI; ",
      "labels are BH-FDR stars (* < 0.05, ** < 0.01, *** < 0.001). ",
      "Day_24_KLH has no nonROI pair."
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(size = 9, colour = "black"),
    legend.position = "bottom"
  )
ggsave(file.path(out_dir, "roi_level_paired_dots_pval.pdf"),
       plot = roi_level_paired_dots_pval,
       width = 8, height = 4.5)

panel1 <- ggplot(panel1_pts, aes(x = x, y = log2CP10K)) +
  geom_hline(data = nt_ref, aes(yintercept = nt_mean),
             linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_line(aes(group = interaction(SampleID, Cohort)),
            colour = "grey65", linewidth = 0.3) +
  geom_linerange(data = panel1_emm,
                 aes(x = x, ymin = emm_low, ymax = emm_high),
                 inherit.aes = FALSE, linewidth = 0.4) +
  geom_crossbar(data = panel1_emm,
                aes(x = x, y = emm, ymin = emm, ymax = emm),
                inherit.aes = FALSE, width = 0.28, linewidth = 0.4) +
  geom_point(aes(fill = region_group, size = log(area)),
             shape = 21, colour = "black", stroke = 0.25, alpha = 0.9) +
  facet_wrap(~ gene, scales = "free_y", ncol = 3) +
  scale_x_continuous(breaks = x_pos, labels = x_labels[cohort_levels],
                     expand = expansion(add = 0.45)) +
  scale_fill_manual(values = region_group_colors, name = "Region") +
  scale_size_continuous(range = c(1.2, 4.5), name = expression(ln(hexbins))) +
  labs(
    x = "BCMA treatment / day",
    y = expression(log[2]*"(counts per 10K BM hexbins)"),
    title = "Fig 5h: per-unit-area expression, one point per ROI",
    subtitle = paste0(
      "Lines join ROI and nonROI of the same mouse. Crossbars are quasi-Poisson ",
      "marginal means (95% CI)\nwith a log(n_hex) area offset. Dashed line = NT mean."
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(size = 9, colour = "black"),
    legend.position = "bottom"
  )

ggsave(file.path(out_dir, "fig5h_paired_roi_dotplot.pdf"),
       panel1, width = 9, height = 5)

## ---------------------------------------------------------------------------
## 7. Panel 2 -- forest plot of the contrasts (the actual inference)
## ---------------------------------------------------------------------------
contrast_levels_panel2 <- c(
  ## F1: ROI vs nonROI, KLH then BCMA within each day
  "Day_3_KLH_ROI_vs_nonROI",
  "Day_6_KLH_ROI_vs_nonROI",
  
  "Day_3_BCMA_ROI_vs_nonROI",
  "Day_6_BCMA_ROI_vs_nonROI",
  "Day_24_BCMA_ROI_vs_nonROI",
  ## F2: each ROI cohort vs NT, KLH then BCMA within day
  "Day_3_KLH_ROI_vs_NT",
  "Day_6_KLH_ROI_vs_NT",
  "Day_24_KLH_ROI_vs_NT",
  
  "Day_3_BCMA_ROI_vs_NT",
  "Day_6_BCMA_ROI_vs_NT",
  "Day_24_BCMA_ROI_vs_NT"
)
contrast_levels_panel2 <- contrast_levels_panel2[
  contrast_levels_panel2 %in% unique(as.character(contrasts_area$contrast))
]
## Build panel_lab levels in that contrast order (rev so first appears at top)
panel_lab_order <- {
  fam_of <- contrasts_area %>%
    dplyr::distinct(contrast, family) %>%
    dplyr::mutate(contrast = as.character(contrast), family = as.character(family))
  fam_of <- fam_of[match(contrast_levels_panel2, fam_of$contrast), ]
  paste0(sub("_.*", "", fam_of$family), " | ", fam_of$contrast)
}

forest_df <- contrasts_area %>%
  dplyr::mutate(
    panel_lab = paste0(sub("_.*", "", as.character(family)), " | ", as.character(contrast)),
    panel_lab = factor(panel_lab, levels = rev(panel_lab_order)),
    gene      = factor(gene, levels = rev(genes_in_csv)),
    is_sig    = !is.na(FDR) & FDR < 0.05
  )

# panel_lab order follows contrast_levels_panel2
panel2 <- ggplot(forest_df, aes(x = log2FC, y = panel_lab )) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55", linewidth = 0.3) +
  geom_linerange(aes(xmin = CI_low, xmax = CI_high, colour = is_sig),
                 linewidth = 0.45) +
  geom_point(aes(colour = is_sig), size = 1.6) +
  geom_text(aes(label = stars), vjust = -0.35, size = 3.2, colour = "black") +
  facet_grid(rows=vars(family),cols=vars(gene), scales = "free",space='free') +
  scale_colour_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "grey55"),
                      name = "FDR < 0.05") +
  labs(
    x = expression(log[2]*" fold change (per unit BM area)"),
    y = NULL,
    title = "Fig 5h: contrast estimates with 95% CI",
    subtitle = "Quasi-Poisson GLM, ROI-level units, \nlog(n_hex) offset; BH-FDR across genes within each contrast"
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 8),
    legend.position = "bottom"
  )

ggsave(file.path(out_dir, "fig5h_forest_compact.pdf"),
       panel2, width = 6, height = 4, limitsize = FALSE)

## ---------------------------------------------------------------------------
## 8. Panel 3 -- compact log2FC heatmap with FDR stars
## ---------------------------------------------------------------------------

heat_df <- contrasts_area %>%
  dplyr::mutate(
    gene     = factor(gene, levels = rev(genes_in_csv)),
    contrast = factor(contrast, levels = unique(contrast))
  )

## A handful of very large fold changes would otherwise flatten the whole
## palette, so the scale is capped at the 95th percentile and values beyond it
## are squished to the end colours.
lim <- max(1, as.numeric(stats::quantile(abs(heat_df$log2FC), 0.95, na.rm = TRUE)))
lim <- round(lim, 1)
# [1] "Day_24_BCMA_ROI_vs_nonROI"   "Day_3_BCMA_ROI_vs_nonROI"    "Day_3_KLH_ROI_vs_nonROI"     "Day_6_BCMA_ROI_vs_nonROI"    "Day_6_KLH_ROI_vs_nonROI"    
#  [6] "Day_24_BCMA_vs_KLH_ROI"      "Day_3_BCMA_vs_KLH_ROI"       "Day_3_BCMA_vs_KLH_nonROI"    "Day_6_BCMA_vs_KLH_ROI"       "Day_6_BCMA_vs_KLH_nonROI"   
# [11] "Day_24_BCMA_ROI_vs_NT"       "Day_24_BCMA_nonROI_vs_NT"    "Day_24_KLH_ROI_vs_NT"        "Day_24_vs_Day_6_BCMA_ROI"    "Day_24_vs_Day_6_BCMA_nonROI"
# [16] "Day_24_vs_Day_6_KLH_ROI"     "Day_3_BCMA_ROI_vs_NT"        "Day_3_BCMA_nonROI_vs_NT"     "Day_3_KLH_ROI_vs_NT"         "Day_3_KLH_nonROI_vs_NT"     
# [21] "Day_6_BCMA_ROI_vs_NT"        "Day_6_BCMA_nonROI_vs_NT"     "Day_6_KLH_ROI_vs_NT"         "Day_6_KLH_nonROI_vs_NT"      "Day_6_vs_Day_3_BCMA_ROI"    
# [26] "Day_6_vs_Day_3_BCMA_nonROI"  "Day_6_vs_Day_3_KLH_ROI"      "Day_6_vs_Day_3_KLH_nonROI"   "Day_3_ROIgap_BCMA_vs_KLH"    "Day_6_ROIgap_BCMA_vs_KLH"  
# Order as: Day3, Day6, Day24; KLH first then BCMA; then vs NT
panel3_contrast_levels <- c(
  ## F1: ROI vs nonROI, KLH then BCMA within each day
  "Day_3_KLH_ROI_vs_nonROI",
  "Day_6_KLH_ROI_vs_nonROI",
  
  "Day_3_BCMA_ROI_vs_nonROI",
  "Day_6_BCMA_ROI_vs_nonROI",
  "Day_24_BCMA_ROI_vs_nonROI",
  ## F2: each ROI cohort vs NT, KLH then BCMA within day
  "Day_3_KLH_ROI_vs_NT",
  "Day_6_KLH_ROI_vs_NT",
  "Day_24_KLH_ROI_vs_NT",
  
  "Day_3_BCMA_ROI_vs_NT",
  "Day_6_BCMA_ROI_vs_NT",
  "Day_24_BCMA_ROI_vs_NT"
)
# Clean out any unmatched levels
panel3_contrast_levels <- panel3_contrast_levels[panel3_contrast_levels %in% unique(heat_df$contrast)]

panel3 <- heat_df %>%
  dplyr::mutate(
    contrast = factor(contrast, levels = panel3_contrast_levels)
  ) %>%
  ggplot( aes(x = contrast, y = gene, fill = log2FC)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = stars), size = 3, colour = "black", vjust = 0.78) +
  facet_grid(~ family, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       midpoint = 0, limits = c(-lim, lim),
                       oob = scales::squish,
                       name = expression(log[2]*"FC")) +
  labs(
    x = NULL, y = NULL,
    title = "Fig 5h: per-unit-area log2 fold changes",
    subtitle = paste0(
      "* FDR < 0.05, ** < 0.01, *** < 0.001 \n(BH across genes within each contrast). \n",
      "Fill capped at +/-", lim, " log2FC."
    )
  ) +
  theme_classic(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 8),
    axis.line = element_blank(),
    axis.ticks = element_blank()
  )

ggsave(file.path(out_dir, "fig5h_logfc_heatmap.pdf"),
       panel3, width = 4, height = 3, limitsize = FALSE)

## ---------------------------------------------------------------------------
## 9. Descriptive ROI-level boxplot (supplementary, no p-values)
## ---------------------------------------------------------------------------
## Descriptive ROI-level boxplot. Inference is also ROI-level (Models A/B).

gene_roi_sample_summary$log2CP10K <- log2(
  gene_roi_sample_summary$sum_count_expr / gene_roi_sample_summary$n_hex * 1e4
)

gene_roi_plot_cp10k <- ggplot(
  gene_roi_sample_summary,
  aes(x = Cohort, y = log2CP10K, fill = region_group)
) +
  geom_boxplot(
    outlier.shape = NA,
    position = position_dodge2(width = 0.8, preserve = "single"),
    width = 0.7,
    linewidth = 0.3
  ) +
  geom_point(
    aes(group = region_group),
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
    size = 1.2,
    shape = 21,
    color = "black",
    stroke = 0.2
  ) +
  facet_wrap(~gene, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = region_group_colors) +
  scale_x_discrete(labels = x_labels) +
  labs(
    x = "BCMA treatment / day",
    y = "log2(count per 10K hex bins)",
    fill = "Region",
    title = "Fig 5h: per-unit-area expression, one point per ROI",
    subtitle = "ROI-level units, matching the quasi-Poisson models"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 12),
    strip.background = element_blank()
  )

ggsave(file.path(out_dir, "fig5h_roi_level_descriptive_boxplot.pdf"),
       gene_roi_plot_cp10k, width = 8, height = 3)

message("\nAll outputs written to ", out_dir)

