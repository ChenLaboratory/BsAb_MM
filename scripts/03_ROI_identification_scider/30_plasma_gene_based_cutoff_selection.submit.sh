#!/bin/bash
#SBATCH --job-name=plasma_gene_roi_sel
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
#   mkdir -p logs && sbatch scripts/03_ROI_identification_scider/30_plasma_gene_based_cutoff_selection.submit.sh
# PROSEG_XENIUM_DIR and ALL_CELLS_OBS_CSV must be exported (see README, "External inputs").
proj_root="${MM_ROOT:-${SLURM_SUBMIT_DIR}}"
out_root="${proj_root}/output/plasma_gene_roi_selected"
rscript="${proj_root}/scripts/03_ROI_identification_scider/30_plasma_gene_based_cutoff_selection.R"
setting_csv="${proj_root}/data/04_scider_ROI/20260828_plasma_gene_roi_selected_params_v3.csv"
mkdir -p "${out_root}"

# Same order as HTML / selected CSV sample set
samples=(
  BCMA_109LT
  BCMA_109RF
  BCMA_113RF
  BCMA_120LF
  BCMA_120RF
  BCMA_313
  BCMA_337LL
  BCMA_337RL
  BCMA_343
  BCMA_345
  BCMA_347
  BCMA_366
  BCMA_368
  BCMA_368LH
  BCMA_368RT
  KLH_315
  KLH_344
  KLH_354
  KLH_354LT
  KLH_358
  KLH_360
  KLH_367
  KLH_373
  KLH_376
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
echo "setting_csv=${setting_csv}"
echo "out_dir=${out_dir}"

source /etc/profile.d/modules.sh
module load R/4.5.2 ImageMagick proj gdal geos

cd "${proj_root}"
Rscript "${rscript}" \
  "SampleID='${sample_id}'" \
  "setting_csv='${setting_csv}'" \
  "out_dir='${out_dir}'"
