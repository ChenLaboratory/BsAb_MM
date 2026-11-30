import rapids_singlecell as rsc
import scanpy as sc 
import gc
import pandas as pd 
import sys
import glob
import scipy.sparse as sp
import anndata
from tqdm import tqdm
import numpy as np
import time
import os
import matplotlib.pyplot as plt

# MM_ROOT = folder that contains data/ and scripts/ (Sample_Meta.txt is shipped in data/)
sample_names = pd.read_csv(os.path.join(os.environ["MM_ROOT"], "data", "Sample_Meta.txt"),sep=" ")

out_h5ad=sys.argv[1]

print(sample_names)

# %%
filtered_samples = sample_names[~sample_names.SampleName.isin(['BCMA_320','BCMA_251','BCMA_255'])]

# %%
filtered_samples

# %%
print(filtered_samples.SampleName)

gc.collect()

# Base path for all samples
base_dir = '../output/segmentation/proseg_xenium/'

# Loop over sample indices
adatas = {}
for sample_name in tqdm(filtered_samples.SampleName):
    xenium_folder = "proseg_" + sample_name
    
    # Construct full folder path
    folder_dir = os.path.join(base_dir, xenium_folder)
    print(folder_dir)
    # The main Xenium count matrix file
    h5_file = os.path.join(folder_dir, 'outs','cell_feature_matrix.h5')

    print(f"📂 Loading sample {sample_name}: {h5_file}")
    
    # Read Xenium data into AnnData (Scanpy supports this directly)
    adata = sc.read_10x_h5(h5_file)
    
    # Optionally add metadata to track sample origin
    adata.obs['SampleName'] = sample_name
    #adata.obs['BatchID'] = sample_names["BatchID"][sample_names['SampleName'] == sample_name].values[0]
    #adata.obs['Cohort'] = sample_names["Cohort"][sample_names['SampleName'] == sample_name].values[0]
    adata.obs.index = [str(sample_name) + "_Cell" + str(i) for i in adata.obs.index]
    adatas[sample_name] = adata.copy()

print(adatas)

# for sample_name in tqdm(filtered_samples.SampleName):
#     sc_list[sample_name] = sc.read_csv("../output/segmentation/proseg2.0.5/" + sample_name+ "/expected-counts.csv.gz")
#     sc_list[sample_name].X = sp.csr_matrix(sc_list[sample_name].X)
#     cell_meta = pd.read_csv("../output/segmentation/proseg2.0.5/" + sample_name+ "/cell-metadata.csv.gz")
#     cell_meta['SampleName'] = sample_name   
#     sc_list[sample_name].obs = cell_meta
#     sc_list[sample_name].obs.index = [str(sample_name) + "_Cell" + str(i) for i in sc_list[sample_name].obs.index]
    

# %%
gc.collect()

# %%
sc_join = anndata.concat(adatas)
print(sc_join.shape)

print(sc_join.obs.head())
# %%
del adatas


print(sc_join.X.size)

sc_join.write(out_h5ad)
print("Saved joined AnnData to", out_h5ad)

