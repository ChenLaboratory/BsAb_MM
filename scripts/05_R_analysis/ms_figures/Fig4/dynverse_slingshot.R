.libPaths()
devtools::install_github("dynverse/dyno")
suppressPackageStartupMessages({
  library(dyno)
  library(patchwork)
  library(janitor)
  library(Matrix)
  library(qs2)
  library(Seurat)
})

# prepare dyno installation
config <- babelwhale::create_singularity_config(cache_dir = Sys.getenv("SINGULARITY_CACHE_DIR", unset = file.path(path.expand("~"), ".singularity.cache")))
library(tidyverse)
library(tislingshot)#_slingshot)

babelwhale::set_default_config(config)
# dynwrap::test_singularity_installation(detailed = TRUE)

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
seu <- readRDS("data/20251124_cd8t_cells_add_labels_add_raw_counts.rds")

Idents(seu) <- "cd8t_cells_leiden1"
seu <- RenameIdents(
  seu,
  `0`  = "Trans_proliferative",
  `1`  = "Early activated",
  `2`  = "Myeloid-like contamination", #[Early differentiating Naive cells, is this Naive-like too?]
  `3`  = "Stem-like",
  `4`  = "Trans_proliferative",
  `5`  = "Trans_effector",
  `6`  = "Stem-like",
  `7`  = "Terminally differentiated",
  `8`  = "Naive-like",
  `9`  = "Mixed_myeloid", #[Mixed myeloid cluster]
  `10` = "Stem-like",
  `11` = "Stem-like",
  `12` = "Trans_effector",
  `13` = "Trans_proliferative"
)
seu@meta.data$cell_type <- Idents(seu)

# order for pseudotime ----
# Naive (cluster 8 with caveat some contaminating non-naive stem-like cells in there because the markers are overlapping)
# Early activated cells (cluster 1),
# Trans_1/proliferative (Clusters 0, 4, 13)
# Trans_2/effector (Cluster 5, 12)
# Stem-like/less differentiated clusters (Clusters 3, 6, 10, 11)
# Terminally differentiated cells (Cluster 7).

set.seed(20260610)
# # equal sampling of all clusters except mixed myeloid ----
# 1. Define your target clusters
target_clusters <- c(0:1, 3:8, 10:13)
# 2. Filter metadata for target clusters and calculate downsample size per cluster
library(dplyr)
library(ggplot2)
meta <- seu@meta.data %>% 
  mutate(cell_id = rownames(.)) %>% 
  filter(cd8t_cells_leiden1 %in% target_clusters)
# Calculate equal allocation per cluster (max 20k cells total)
target_per_cluster <- floor(20000 / length(target_clusters))
# 3. Randomly sample from each cluster
sampled_cells <- meta %>% 
  group_by(cd8t_cells_leiden1) %>% 
  slice_sample(n = target_per_cluster, replace = FALSE) %>% 
  pull(cell_id)
# 4. Subset your original Seurat object
sub <- subset(seu, cells = sampled_cells)

# add timepoint
sub@meta.data <- sub@meta.data %>%
  mutate(timepoint = case_when(
    Cohort %in% c("Day_24_BCMA", "Day_24_KLH")   ~ 24,
    Cohort %in% c("Day_3_BCMA", "Day_3_KLH")     ~ 3,
    Cohort %in% c("Day_6_BCMA", "Day_6_KLH")     ~ 6,
    Cohort == "NT"                               ~ 0,
    TRUE                                            ~ NA # Catch-all
  ))
sub$timepoint <- as.integer(sub$timepoint)
# create dyno object:
countsdata <- Matrix::t(as(as.matrix(sub@assays$RNA@counts), 'sparseMatrix'))
scaledata <- Matrix::t(as(as.matrix(sub@assays$RNA@data), 'sparseMatrix'))

dyn.cds <- wrap_expression(counts = countsdata, expression = scaledata)
dyn.cds <- add_grouping(dyn.cds, sub$cell_type)
dyn.cds <- add_prior_information(dyn.cds, timecourse_continuous = sub$timepoint)

# guidelines <- guidelines_shiny(dyn.cds)
# methods_selected <- guidelines$methods_selected
methods_selected <- "slingshot" #, "paga","paga_tree", "scorpius" , "angle")

# manual run of dynverse tislingshot 
priors <- list(
  start_id = colnames(sub)[sub$cell_type == "Naive-like"], 
  end_id = colnames(sub)[sub$cell_type == "Terminally differentiated"], 
  dimred = sub@reductions$Xumap_@cell.embeddings,
  groups_id = sub$cell_type,
  timecourse_continuous = sub$timepoint
)
parameters <- c(cluster_method = 'clara')

source("scripts/05_R_analysis/ms_figures/Fig4/manual_dynverse_slingshot.R")
model_slingshot <- run_manual_dynverse_slingshot(
  expression = dyn.cds$expression, 
  parameters = parameters, 
  priors = priors
)
# add root to slingshot model for plotting:
cells2 <- colnames(sub)[sub$cell_type == "Naive-like"] # using clusters defined by Seurat
model_slingshot <- add_root(model_slingshot, root_cell_id = sample(cells2, 1))

# # save model
dir.create("figures/cd8tcells", recursive = TRUE, showWarnings = FALSE)
qs_save(model_slingshot, "figures/cd8tcells/dynverse.slingshot.noMyeloidnoCluster2.20K.root8.qs")

# plot
# patchwork::wrap_plots(
#   plot_dimred(model_slingshot) + ggtitle("Cell ordering"),
#   plot_dimred(model_slingshot, grouping = group_onto_nearest_milestones(model_slingshot)) + ggtitle("Cell grouping"),
#   plot_dimred(model_slingshot, grouping = sub$cell_type) + ggtitle("Cell type"),
#   plot_dimred(model_slingshot, "pseudotime", pseudotime = calculate_pseudotime(model_slingshot), label_milestones = TRUE,
#               color_milestones = "auto") + ggtitle("Pseudotime")
# )

plot_dimred(model_slingshot, grouping = group_onto_nearest_milestones(model_slingshot)) + 
  ggtitle("Cell grouping")

# customise plot
p <- plot_dimred(model_slingshot, "pseudotime", 
                 pseudotime = calculate_pseudotime(model_slingshot),
                 label_milestones = TRUE,
                 color_milestones = "given") + 
  ggtitle("Pseudotime") 

p$layers <- lapply(p$layers, function(layer) {
  if (inherits(layer$geom, "GeomLabel") || inherits(layer$geom, "GeomLabelRepel")) {
    # Set background to solid white
    layer$aes_params$fill <- "white"
    # Ensure full opacity for the background
    layer$aes_params$alpha <- 1 
  }
  return(layer)
})
dir.create("figures/manuscript", recursive = TRUE, showWarnings = FALSE)
pdf("figures/manuscript/cd8tcells_pseutime.pdf")
print(p)
dev.off()
