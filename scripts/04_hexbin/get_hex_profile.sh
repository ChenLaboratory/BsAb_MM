#! /bin/bash
#SBATCH --job-name=assign_hex_cid_hexbin
#SBATCH --output=assign_hex_cid_hexbin.out
#SBATCH --error=assign_hex_cid_hexbin.err
#SBATCH --time=1:00:00
#SBATCH --partition=regular
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
module load R/4.5.2
Rscript ../assign_hex_cid_hexbin_cli.R all_cells.obs.fig4a.csv fig4_hexbin40_with_cid.csv 16