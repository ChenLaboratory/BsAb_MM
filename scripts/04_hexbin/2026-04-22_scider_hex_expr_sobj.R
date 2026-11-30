# Title: 2026-04-22_scider_hex_expr_sobj

# Setup
.libPaths("/vast/projects/CDFC/rlyu/Projects/Mouse_Myeloma_2025/renvs/")
# Load required libraries
suppressPackageStartupMessages({
  library(sciderHex)
  library(SingleCellExperiment)
  library(SpatialExperiment)
  library(ggplot2)
  library(Seurat)
})

# Load the nuc expression matrix
args <- (commandArgs(trailingOnly = TRUE))

for (i in seq_len(length(args))) {
  eval(parse(text = args[[i]]))
}

print(SampleID)
print(gridSize)
print(out_hex_rds)
gridSize = as.numeric(gridSize)
# Define sample ID and directory
# SampleID <- "BCMA_313"
## Xenium Ranger import-segmentation output (not shipped): <PROSEG_XENIUM_DIR>/proseg_<sample>/outs/
proseg_dir <- Sys.getenv("PROSEG_XENIUM_DIR", unset = "")
if (!nzchar(proseg_dir)) stop("Set PROSEG_XENIUM_DIR to the folder that holds proseg_<sample>/outs/.")

# Load counts data
counts <- Matrix::readMM(paste(proseg_dir, paste0("proseg_",SampleID), "outs/cell_feature_matrix/matrix.mtx.gz", sep = "/"))
dim(counts)
feature_names <- read.table(paste(proseg_dir, paste0("proseg_",SampleID), 
                                  "outs/cell_feature_matrix/features.tsv.gz", sep = "/"),
                            sep = '\t')

# Load metadata
meta_data <- read.delim(paste(proseg_dir,  paste0("proseg_",SampleID),  "outs/cells.csv.gz", sep = "/"), sep = ",")
rownames(meta_data) <- colnames(counts) <- meta_data$cell_id
rownames(counts) <- feature_names$V2
# Create SpatialExperiment object
spe <- SpatialExperiment::SpatialExperiment(
  assays = list(counts = counts),
  sample_id = SampleID,
  colData = meta_data,
  rowData=feature_names,
  spatialCoordsNames = c("x_centroid", "y_centroid")
)
spe$cell_type <- "All"
spe <- gridDensity(spe,grid.length.x = gridSize)
spe_gr <- gridSPE(spe)
keep <- colData(spe_gr)$LibSize > 50
dim(spe_gr)
sum(keep)
spe_gr <- spe_gr[, keep]
p1 = plotGrid(spe_gr, feature = "Sdc1", type = "log") + scale_y_reverse()
p1
saveRDS(spe_gr, out_hex_rds)