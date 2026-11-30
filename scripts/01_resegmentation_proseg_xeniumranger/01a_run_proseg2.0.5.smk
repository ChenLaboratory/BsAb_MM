
import os
import pandas as pd

# Raw Xenium runs (not shipped): <XENIUM_DATA_DIR>/<BatchFolder>/<XeniumFolder>/transcripts.parquet
data_dir = os.environ["XENIUM_DATA_DIR"].rstrip("/") + "/"
# Sample sheet shipped in the package; MM_ROOT = folder that contains data/ and scripts/
sample_meta = os.path.join(os.environ["MM_ROOT"], "data", "Sample_Meta.txt")
sample_df = pd.read_csv(sample_meta, sep=" ")

def match_sample_name_dir(wildcards):
    #return data_dir + targets_df[targets_df.Sample==wildcards.s_n].Folder.values[0] + "/transcripts.parquet"
    batchfoler = sample_df[sample_df.SampleName==wildcards.s_n].BatchFolder.values[0]
    folder = sample_df[sample_df.SampleName==wildcards.s_n].XeniumFolder.values[0]
    res = data_dir +batchfoler+ "/"+folder+"/transcripts.parquet"
    res = str.replace(res, "//", "/")  # Ensure no double slashes  
    res = str.replace(res, "/./", "/")  # Ensure no "/./" slashes  
      
    return res

batch2_and_3 = sample_df[sample_df.BatchID!="Batch23"].SampleName.values
mem_require = {
    "BCMA_251":19714.20,
    "BCMA_313":55662.14,
    "BCMA_320":31512.00,
    "BCMA_337LL":25003.01,
    "BCMA_337RL":52389.21,
    "BCMA_343":43262.30,
    "BCMA_345":19717.51,
    "BCMA_347":51822.54,
    "BCMA_366":88354.80,
    "BCMA_368":57924.14,
    "KLH_315":81543.61,
    "KLH_344":47243.07,
    "KLH_354":76486.57,
    "KLH_358":82387.89,
    "KLH_360":23680.72,
    "KLH_367":124915.16,
    "KLH_373":126032.89,
    "KLH_376":43814.43,
    "KLH_417":11582.98,
    "NT_35":44689.52,
    "NT_41":49766.91,
    "NT_42":18958.15
}

def get_mem_mb(wildcards, attempt):
    return mem_require[wildcards.s_n] + 30000



rule all:
    input:
        expand("../output/segmentation/proseg2.0.5/{s_n}/expected-counts.csv.gz", s_n = sample_df.SampleName.values)

rule run_proseg:
    input:
        transcript_file = match_sample_name_dir,
        proseg_bin = os.environ["PROSEG_BIN"]  # proseg 2.0.5 executable
    output:
        out_seg_files = "../output/segmentation/proseg2.0.5/{s_n}/expected-counts.csv.gz"
    log:
        "../output/segmentation/proseg2.0.5/logs/{s_n}_proseg.log"
    benchmark:
        "../output/segmentation/proseg2.0.5/benchmarks/{s_n}_proseg.benchmark"
    resources:
        cpus = 16,
        mem = get_mem_mb
    params:
        slurm_out = "../output/segmentation/proseg2.0.5/logs/{s_n}_proseg_slurm.out",
        output_path = "../output/segmentation/proseg2.0.5/{s_n}/"
    shell:
        """
            {input.proseg_bin} --xenium {input.transcript_file} --output-path {params.output_path} > {log}
        """
    
## the last sample, RL is wrong
## the sample name BCMA_337 should be named with RL, LL