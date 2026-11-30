#integrate 4 batches

rule all:
    input:
        expand(
            ["../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium.h5ad",
            "../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium_filtered_clustered.h5ad"]),

rule buildAnndata:
    input:
        script="../code/join4batches_anndata_proseg_xenium.py",
    output:
        out_h5ad="../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium.h5ad"
    params:
        slurm_out = "../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium.h5ad.slurm.out",
    log:
        "../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium.h5ad.log"
    resources:
        mem=180000,
        gpus=1,
        cpus=2
    shell:
        """
            module load micromamba
            eval "$(micromamba shell hook --shell bash)"
            micromamba activate rapids_singlecell
            python -u {input.script} {output.out_h5ad} >> {log}
            micromamba deactivate
        """   



rule run_leiden_cluster:
    input:
        script="../code/run_leiden_allsamples.py",
        input_h5ad="../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium.h5ad"

    output:
        out_h5ad="../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium_filtered_clustered.h5ad"
    params:
        slurm_out = "../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium_filtered_clustered.h5ad.slurm.out",
    log:
        "../output/expr/proseg2.0.5/alljoin_4batches_proseg_xenium/alljoin_4batches_proseg_xenium_filtered_clustered.h5ad.log"
    resources:
        mem=180000,
        gpus=1,
        cpus=2
    shell:
        """
            module load micromamba
            eval "$(micromamba shell hook --shell bash)"
            micromamba activate rapids_singlecell
            python -u {input.script} {input.input_h5ad} {output.out_h5ad} >> {log}
            micromamba deactivate
        """   