# Title: 30_plasma_gene_based_cutoff_selection
# Date: 2026-08-28
# Apply per-sample plasma-gene ROI cutoffs from the HTML selector CSV
# (Sdc1 + Jchain + Prdm1 density; not Plasma+T cell-type density).
#
# Args (eval(parse) style):
#   SampleID='BCMA_313'
#   setting_csv='.../20260828_plasma_gene_roi_selected_params_v3.csv'
#   out_dir='.../20260828_plasma_gene_roi_selected/BCMA_313'

.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs/")
suppressPackageStartupMessages({
  library(sciderHex)
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(ggplot2)
  library(gridExtra)
})

args <- commandArgs(trailingOnly = TRUE)
for (i in seq_len(length(args))) {
  eval(parse(text = args[[i]]))
}

print(SampleID)
print(setting_csv)
print(out_dir)

plasma_genes <- c("Sdc1", "Jchain", "Prdm1")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

setting_df <- read.csv(setting_csv, stringsAsFactors = FALSE)
row <- setting_df[setting_df$SampleName == SampleID, , drop = FALSE]
if (nrow(row) != 1L) {
  stop("Expected exactly 1 row for SampleName=", SampleID,
       " in ", setting_csv, "; found ", nrow(row))
}

grid_length_x <- as.numeric(row$grid_length_x[[1]])
ngrid_min <- as.numeric(row$ngrid_min[[1]])
min_density <- as.numeric(row$min_density[[1]])
message(
  "Selected params: grid.length.x=", grid_length_x,
  " ngrid.min=", ngrid_min,
  " min.density=", min_density
)

## Xenium Ranger import-segmentation output (not shipped): <PROSEG_XENIUM_DIR>/proseg_<sample>/outs/
proseg_dir <- Sys.getenv("PROSEG_XENIUM_DIR", unset = "")
if (!nzchar(proseg_dir)) stop("Set PROSEG_XENIUM_DIR to the folder that holds proseg_<sample>/outs/.")
counts <- Matrix::readMM(paste(
  proseg_dir, paste0("proseg_", SampleID),
  "outs/cell_feature_matrix/matrix.mtx.gz",
  sep = "/"
))
dim(counts)

metadata <- read.delim(
  paste(proseg_dir, paste0("proseg_", SampleID), "outs/cells.csv.gz", sep = "/"),
  sep = ","
)
rownames(metadata) <- colnames(counts) <- metadata$cell_id

varnames <- read.delim(
  paste(proseg_dir, paste0("proseg_", SampleID),
        "outs/cell_feature_matrix/features.tsv.gz", sep = "/"),
  sep = "\t",
  col.names = c("EnID", "Symbol", "Feature"),
  header = FALSE
)
rownames(counts) <- varnames$Symbol

counts <- counts[!grepl("NegControl", rownames(counts)), ]
dim(counts)

missing_genes <- setdiff(plasma_genes, rownames(counts))
if (length(missing_genes) > 0L) {
  stop("Missing plasma genes in counts: ", paste(missing_genes, collapse = ", "))
}

spe <- SpatialExperiment::SpatialExperiment(
  assays = list(counts = counts),
  sample_id = SampleID,
  colData = metadata,
  spatialCoordsNames = c("x_centroid", "y_centroid")
)
spe$cell_type <- "All"

## All-cell obs table of the joined, filtered, clustered AnnData (not shipped)
all_cells_obs_csv <- Sys.getenv("ALL_CELLS_OBS_CSV", unset = "")
if (!nzchar(all_cells_obs_csv)) stop("Set ALL_CELLS_OBS_CSV to the *_filtered_clustered_meta_added.obs.csv table.")
celltype_annot <- readr::read_csv(
  all_cells_obs_csv,
  num_threads = 4
)
celltype_annot <- celltype_annot[celltype_annot$SampleName == SampleID, ]
celltype_annot <- data.frame(celltype_annot)
rownames(celltype_annot) <- celltype_annot$index

spe$cell_id <- paste0(SampleID, "_Cell", spe$cell_id)
spe <- spe[, spe$cell_id %in% celltype_annot$index]
spe$draft_annot_leiden1.2 <- celltype_annot[spe$cell_id, "draft_annot_leiden1.2"]
spe$leiden1.2 <- celltype_annot[spe$cell_id, "leiden1.2"]

cohort <- if ("Cohort" %in% colnames(celltype_annot)) {
  as.character(celltype_annot$Cohort[1])
} else {
  "unknown"
}
sample_lab <- paste0(cohort, " ", SampleID)

roi_name_from_spe <- function(spe_obj) {
  hits <- grep("_roi$", names(spe_obj@metadata), value = TRUE)
  gene_hits <- hits[grepl("sdc1|jchain|prdm1", hits, ignore.case = TRUE)]
  if (length(gene_hits) >= 1L) {
    return(gene_hits[[1]])
  }
  if (length(hits) >= 1L) {
    return(hits[[1]])
  }
  NA_character_
}

## Gene densities (+ cell-type densities for comparison plots)
spe <- gridDensity(
  spe,
  id = "draft_annot_leiden1.2",
  feature = plasma_genes,
  grid.length.x = grid_length_x
)

p_gene_raw <- plotDensity(
  spe, plasma_genes, type = "raw", probs = 0, reverseY = TRUE
) +
  labs(fill = "Count") +
  ggtitle(paste0(sample_lab, "\ngene density raw"))

p_gene_log <- plotDensity(
  spe, plasma_genes, type = "log", probs = 0, reverseY = TRUE
) +
  labs(fill = "log") +
  ggtitle(paste0(sample_lab, "\ngene density log"))

p_plasma <- tryCatch({
  plotDensity(spe, coi = "density_plasma", type = "log", probs = 0, reverseY = TRUE) +
    labs(fill = "logCount") +
    ggtitle(paste0(sample_lab, "\nplasma cell-type density"))
}, error = function(e) {
  message("plasma density plot failed: ", e$message)
  ggplot() + theme_void() + ggtitle("No density_plasma")
})

spe <- findROI(
  spe,
  coi = plasma_genes,
  ngrid.min = ngrid_min,
  min.density = min_density,
  method = "connected",
  diag.nodes = TRUE,
  zoom.in = FALSE
)
roi_nm <- roi_name_from_spe(spe)
if (is.na(roi_nm)) {
  stop("findROI produced no *_roi metadata slot")
}
message("ROI slot: ", roi_nm)
message("ROI grids: ", nrow(as.data.frame(spe@metadata[[roi_nm]])))

p_roi <- plotROI(spe, roi = roi_nm, reverseY = TRUE, pt.alpha = 0.01) +
  ggtitle(paste0(
    sample_lab, "\n", roi_nm,
    "\ngrid=", grid_length_x,
    " ngrid.min=", ngrid_min,
    " min.density=", min_density
  ))

out_png <- file.path(out_dir, paste0(SampleID, "_gene_roi.png"))
png(out_png, width = 3000, height = 2000, res = 150)
grid.arrange(
  p_gene_raw, p_gene_log, p_plasma, p_roi,
  nrow = 2, ncol = 2
)
dev.off()

spe <- allocateCells(spe, roi = roi_nm)

# p_copo <- plotCellCompo(spe, roi = roi_nm, id = "draft_annot_leiden1.2")
# png(
#   file.path(out_dir, paste0(SampleID, "_cell_type_composition.png")),
#   width = 1500, height = 2000, res = 150
# )
# print(p_copo)
# dev.off()

## Record chosen params on the object for downstream use
spe$plasma_gene_roi_grid_length_x <- grid_length_x
spe$plasma_gene_roi_ngrid_min <- ngrid_min
spe$plasma_gene_roi_min_density <- min_density

saveRDS(spe, file.path(out_dir, paste0(SampleID, "_spe_roi.rds")))
write.csv(
  as.data.frame(colData(spe)),
  file.path(out_dir, paste0(SampleID, "_roi_assign.csv")),
  row.names = TRUE
)

## Small params sidecar
write.csv(
  data.frame(
    SampleName = SampleID,
    Cohort = cohort,
    grid_length_x = grid_length_x,
    ngrid_min = ngrid_min,
    min_density = min_density,
    roi_name = roi_nm,
    stringsAsFactors = FALSE
  ),
  file.path(out_dir, paste0(SampleID, "_selected_params.csv")),
  row.names = FALSE
)

message("Done ", SampleID, " — wrote SPE / plots under ", out_dir)
