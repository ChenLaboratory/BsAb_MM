

import os
import pandas as pd

# Sample sheet shipped in the package; MM_ROOT = folder that contains data/ and scripts/
sample_meta = os.path.join(os.environ["MM_ROOT"], "data", "Sample_Meta.txt")
sample_df = pd.read_csv(sample_meta, sep=" ")

all_sn = sample_df.SampleName.values


def get_mem(wildcards,attempt):
    return 32000 + attempt * 5000

rule all:
    input:
        expand("../output/expr/proseg2.0.5/hex_sbj_{s_n}/{s_n}_hex_grid{grid_size}expr_obj.rds",
                s_n =all_sn,grid_size = [40])

rule run_get_hex_expr_obj:
    input:
        rscript="../code/2026-04-22_scider_hex_expr_sobj.R",
        sample_proseg_xenium_file = os.environ["PROSEG_XENIUM_DIR"].rstrip("/") + "/proseg_{s_n}/outs/cells.csv.gz"
    output:
        hex_expr_obj_file = "../output/expr/proseg2.0.5/hex_sbj_{s_n}/{s_n}_hex_grid{grid_size}expr_obj.rds"
    params:
        slurm_out = "../output/expr/proseg2.0.5/hex_sbj_{s_n}/logs/{s_n}_hex_grid{grid_size}expr_obj.slurm.out",
    log:
        "../output/expr/proseg2.0.5/hex_sbj_{s_n}/logs/{s_n}_hex_grid{grid_size}expr_obj.rlog"
    resources:
        mem=get_mem,
        cpus=1
    shell:
        """
            module load R/4.5.2 ImageMagick proj gdal geos
            R CMD BATCH  \
                --no-restore --no-save "--args SampleID='{wildcards.s_n}' gridSize='{wildcards.grid_size}' \
                out_hex_rds='{output.hex_expr_obj_file}'" {input.rscript} {log}
        """