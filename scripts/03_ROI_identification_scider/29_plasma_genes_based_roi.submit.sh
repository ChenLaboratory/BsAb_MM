#!/bin/bash
#SBATCH --job-name=plasma_gene_roi
#SBATCH --partition=regular
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=60G
#SBATCH --time=04:00:00
#SBATCH --array=0-28
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

# Submit from the data root (or set MM_ROOT):
#   mkdir -p logs && sbatch scripts/03_ROI_identification_scider/29_plasma_genes_based_roi.submit.sh
# PROSEG_XENIUM_DIR and ALL_CELLS_OBS_CSV must be exported (see README, "External inputs").
proj_root="${MM_ROOT:-${SLURM_SUBMIT_DIR}}"
out_root="${proj_root}/output/plasma_gene_roi_sweep"
rscript="${proj_root}/scripts/03_ROI_identification_scider/29_plasma_genes_based_roi.R"

mkdir -p "${out_root}"

samples=(
  BCMA_113RF
  BCMA_366
  BCMA_368
  BCMA_368LH
  BCMA_368RT
  KLH_367
  KLH_373
  KLH_376
  BCMA_313
  BCMA_343
  BCMA_345
  KLH_315
  KLH_344
  KLH_358
  BCMA_109LT
  BCMA_109RF
  BCMA_120LF
  BCMA_120RF
  BCMA_337LL
  BCMA_337RL
  BCMA_347
  KLH_354
  KLH_354LT
  KLH_360
  KLH_417
  NT_35
  NT_37RF
  NT_41
  NT_42
)

sample_id="${samples[$SLURM_ARRAY_TASK_ID]}"
out_dir="${out_root}/${sample_id}"
mkdir -p "${out_dir}"

echo "Array task ${SLURM_ARRAY_TASK_ID}: sample_id=${sample_id}"
echo "out_dir=${out_dir}"

module load R/4.5.2 ImageMagick proj gdal geos

cd "${proj_root}"
Rscript "${rscript}" "SampleID='${sample_id}'" "out_dir='${out_dir}'"
