#!/bin/bash
#SBATCH --job-name=getHex
#SBATCH --partition=regular
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=04:00:00

snakemake -s 29_get_hex_expr_obj.smk --rerun-incomplete -j 30 --rerun-trigger mtime \
    --retries 0 --cluster "sbatch --mem {resources.mem}  --cpus-per-task={resources.cpus} --partition=regular --output={params.slurm_out}"
