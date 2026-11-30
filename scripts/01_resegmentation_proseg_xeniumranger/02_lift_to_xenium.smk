## choose a couple samples

import os
import pandas as pd

# Raw Xenium runs (not shipped): <XENIUM_DATA_DIR>/<BatchFolder>/<XeniumFolder>/transcripts.parquet
data_dir = os.environ["XENIUM_DATA_DIR"].rstrip("/") + "/"
# Sample sheet shipped in the package; MM_ROOT = folder that contains data/ and scripts/
sample_meta = os.path.join(os.environ["MM_ROOT"], "data", "Sample_Meta.txt")
sample_df = pd.read_csv(sample_meta, sep=" ")

all_samples = sample_df.SampleName.values
all_samples_subset = [x  for x in all_samples if x not in ["KLH_367","KLH_373"] ]  # Only for the last batch


def match_sample_name_dir(wildcards):
    #return data_dir + targets_df[targets_df.Sample==wildcards.s_n].Folder.values[0] + "/transcripts.parquet"
    batchfoler = sample_df[sample_df.SampleName==wildcards.s_n].BatchFolder.values[0]
    folder = sample_df[sample_df.SampleName==wildcards.s_n].XeniumFolder.values[0]
    res = data_dir +batchfoler+ "/"+folder+"/transcripts.parquet"
    res = str.replace(res, "//", "/")  # Ensure no double slashes  
    res = str.replace(res, "/./", "/")  # Ensure no "/./" slashes  
      
    return res

rule all:
    input:
        expand("../output/segmentation/proseg_xenium/{s_n}/complete_{s_n}.log", s_n  = all_samples)

rule prosegToBaysor:
    input:
        proseg_polygons = "../output/segmentation/proseg2.0.5/{s_n}/cell-polygons.geojson.gz",
        proseg_metadata = "../output/segmentation/proseg2.0.5/{s_n}/transcript-metadata.csv.gz"

    output: 
        baysor_transcript_metadata = "../output/segmentation/proseg2.0.5/{s_n}/baysor-transcript-metadata.csv",
        baysor_cell_polygons = "../output/segmentation/proseg2.0.5/{s_n}/baysor-cell-polygons.geojson"
    log:
        "../output/segmentation/proseg2.0.5/logs/{s_n}_proseg_to_baysor.log"
    params:
        slurm_out = "../output/segmentation/proseg2.0.5/logs/{s_n}_proseg_to_baysor_slurm.out",
        proseg_to_baysor_bin = os.environ["PROSEG_TO_BAYSOR_BIN"],  # proseg-to-baysor from the proseg 2.0.5 install
    resources:
        cpus = 8,
        mem = 120000
    shell:
        """
             {params.proseg_to_baysor_bin} --output-transcript-metadata {output.baysor_transcript_metadata} --output-cell-polygons {output.baysor_cell_polygons} {input.proseg_metadata} {input.proseg_polygons}  > {log}
        """

rule lift_xenium:
    input:
        baysor_transcript_metadata = "../output/segmentation/proseg2.0.5/{s_n}/baysor-transcript-metadata.csv",
        baysor_cell_polygons = "../output/segmentation/proseg2.0.5/{s_n}/baysor-cell-polygons.geojson",
        xenium_tx_location = match_sample_name_dir
    resources:
        cpus = 4,
        mem = 80000
    params:
        move_to = "../output/segmentation/proseg_xenium/{s_n}/",
        slurm_out = "../output/segmentation/proseg_xenium/logs/{s_n}_lift_xenium_slurm.out",
        xeniumranger_bin = os.environ["XENIUMRANGER_BIN"]  # Xenium Ranger 4.0 executable
    output: "../output/segmentation/proseg_xenium/{s_n}/complete_{s_n}.log"

    log:    
        "../output/segmentation/proseg2.0.5/logs/{s_n}_lift_xenium.log"


    shell:
        """
            bundle_path={input.xenium_tx_location}
            bundle_path=$(dirname $bundle_path)
            {params.xeniumranger_bin} import-segmentation \
            --id proseg_{wildcards.s_n} \
            --xenium-bundle $bundle_path \
            --viz-polygons {input.baysor_cell_polygons} \
            --transcript-assignment {input.baysor_transcript_metadata} \
            --localcores {resources.cpus} \
            --localmem 90 \
            --units microns 2> {log}
            touch {params.move_to}/complete_{wildcards.s_n}.log
        """
 # --localmem {resources.mem} \
 #           --localmem 90 \
 #            mv -f proseg_{wildcards.s_n}* {params.move_to}

