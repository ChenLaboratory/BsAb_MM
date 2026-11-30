import rapids_singlecell as rsc
import scanpy as sc 
import gc
import numpy as np
import pandas as pd
import matplotlib.pyplot as pt
import os
import sys
import matplotlib.pyplot as plt
# In[3]:

input_h5ad= sys.argv[1]
out_h5ad = sys.argv[2]

print("Input H5AD:", input_h5ad)
print("Output H5AD:", out_h5ad)

sc_join = sc.read_h5ad(input_h5ad)

print(sc_join.shape)


# ## NGenes, NCounts

# In[5]:


sc_join.obs.columns



import rmm
from rmm.allocators.cupy import rmm_cupy_allocator
import cupy as cp

rmm.reinitialize(
    managed_memory=True,  # Allows oversubscription
    pool_allocator=False,  # default is False
    devices=0,  # GPU device IDs to register. By default registers only GPU 0.
)
cp.cuda.set_allocator(rmm_cupy_allocator)


# In[7]:


sc_join.X.size


# In[8]:


rsc.get.anndata_to_GPU(sc_join)
rsc.pp.calculate_qc_metrics(sc_join)

print(np.sum(sc_join.obs["total_counts"] > 3000),np.sum(sc_join.obs["total_counts"] < 50),np.sum(sc_join.obs["n_genes_by_counts"] < 10))

mask = (
    (sc_join.obs["total_counts"] <= 3000)
    & (sc_join.obs["total_counts"] >= 50)
    & (sc_join.obs["n_genes_by_counts"] >= 10)
)
sc_join = sc_join[mask].copy()
print("After filtering:", sc_join.shape)

print("Add raw count to layers counts")
sc_join.layers["counts"] = sc_join.X.copy()

## Either add .copy or add a counts layer before the rsc.normalize_total, it is fine.
# or call .make_obs_name_unique, it is fine too.
print("After initial assignment, the counts:")
print(sc_join.layers["counts"].data)

print("After initial assignment, the X")
print(sc_join.X.data)

rsc.pp.normalize_total(sc_join, target_sum=1e4)
print("After normalize_total assignment, the X")
print(sc_join.X.data)
print("After normalize_total assignment, the counts")
print(sc_join.layers["counts"].data)

rsc.pp.log1p(sc_join)
print("After log1p assignment, the X")
print(sc_join.X.data)
print("After log1p assignment, the counts")
print(sc_join.layers["counts"].data)

rsc.pp.highly_variable_genes(sc_join, n_top_genes=5000, flavor="cell_ranger")
print("After highly_variable_genes assignment, the X")
print(sc_join.X.data)
print("After highly_variable_genes assignment, the counts")
print(sc_join.layers["counts"].data)


sc_join.raw = sc_join
print("After raw assignment, the .raw.X")
print(sc_join.raw.X.data)

rsc.pp.scale(sc_join, max_value=10)
print("After scale assignment, the X")
print(sc_join.X.data)
print("After scale assignment, the .raw.X")
print(sc_join.raw.X.data)
print("After scale assignment, the counts")
print(sc_join.layers["counts"].data)

rsc.tl.pca(sc_join, n_comps=50)
out_dir = os.path.dirname(out_h5ad)


sc.pl.pca_variance_ratio(sc_join, log=True, n_pcs=50,show=False)
plt.savefig(out_dir + "/pca_variance_ratio.png", dpi=150)
plt.close()


rsc.get.anndata_to_CPU(sc_join)

rsc.pp.neighbors(sc_join, n_neighbors=15, n_pcs=20)
rsc.tl.umap(sc_join)
rsc.tl.tsne(sc_join, n_pcs=20)

rsc.tl.leiden(sc_join, resolution=0.5, key_added="leiden0.5")
rsc.tl.leiden(sc_join, resolution=1, key_added="leiden1")
rsc.tl.leiden(sc_join, resolution=1.2, key_added="leiden1.2")

rsc.tl.louvain(sc_join, resolution=0.6, key_added="louvain0.6")
rsc.tl.louvain(sc_join, resolution=0.8, key_added="louvain0.8")
rsc.tl.louvain(sc_join, resolution=1, key_added="louvain1")

print(sc_join.obs.head())

#sc_join.obs["leiden1"] = sc_join.obs["leiden"]
sample_meta = pd.read_csv(os.path.join(os.environ["MM_ROOT"], "data", "Sample_Meta.txt"),sep=" ")
print(sample_meta.head())

sc_join.obs = (
    sc_join.obs
    .reset_index()
    .merge(sample_meta, on="SampleName", how="left")
    .set_index("index")
)
print(sc_join.obs.head())

sc.pl.pca(sc_join,color=["Cohort","BatchID"],legend_loc="on data",show=False)
plt.savefig(out_dir  + "/pca_cbatch.png", dpi=150)
plt.close()


sc.pl.umap(sc_join, color=["Cohort","BatchID"],legend_loc="on data",show=False)
plt.savefig(out_dir  + "/umap_cbatch.png", dpi=150)
plt.close()

sc.pl.umap(sc_join, color=["leiden0.5","leiden1"],legend_loc="on data",show=False)
plt.savefig(out_dir  + "/umap_leiden.png", dpi=150)
plt.close()


sc.pl.tsne(sc_join, color=["Cohort","BatchID"],legend_loc="on data",show=False)
plt.savefig(out_dir  + "/tsne_cbatch.png", dpi=150)
plt.close()

sc.pl.tsne(sc_join, color=["leiden0.5","leiden1"],legend_loc="on data",show=False)
plt.savefig(out_dir  + "/tsne_leiden.png", dpi=150)
plt.close()



sc.tl.rank_genes_groups(sc_join, "leiden0.5", method="wilcoxon", n_genes=20)
sc.pl.rank_genes_groups(sc_join, n_genes=20, sharey=False, show=False)

plt.savefig(out_dir  + "/rank_genes_wilcoxon_leiden0.5.pdf", dpi=150)
plt.close()


sc.pl.rank_genes_groups_dotplot(sc_join,n_genes=15, show=False,dendrogram=True)
plt.savefig(out_dir  + "/rank_genes_dotplot_wilcoxon_leiden0.5.pdf", dpi=150)
plt.close()

sc.pl.rank_genes_groups_dotplot(sc_join,n_genes=10, show=False,dendrogram=True, standard_scale="var",swap_axes=True)
plt.savefig(out_dir  + "/rank_genes_dotplot_wilcoxon_std_var_leiden0.5.pdf", dpi=150)
plt.close()


groups = sc_join.uns['rank_genes_groups']['names'].dtype.names

# Combine results for all groups into one DataFrame
df_all = pd.concat(
    [sc.get.rank_genes_groups_df(sc_join, group=group,pval_cutoff=0.01,log2fc_min=.5).assign(group=group) for group in groups],
    axis=0
)
print(df_all.head())
df_all.to_csv(out_dir + "/rank_genes_groups_wilcoxon_leiden0.5_lfc0.5.csv", index=False)



sc.tl.rank_genes_groups(sc_join, "leiden1", method="wilcoxon", n_genes=20)
sc.pl.rank_genes_groups(sc_join, n_genes=20, sharey=False, show=False)
plt.savefig(out_dir  + "/rank_genes_wilcoxon_leiden1.pdf", dpi=150)
plt.close()


sc.pl.rank_genes_groups_dotplot(sc_join, n_genes=10, show=False,dendrogram=True)
plt.savefig(out_dir  + "/rank_genes_dotplot_wilcoxon_leiden1.pdf", dpi=150)
plt.close()

sc.pl.rank_genes_groups_dotplot(sc_join, n_genes=10, show=False,dendrogram=True,standard_scale="var",swap_axes=True)
plt.savefig(out_dir  + "/rank_genes_dotplot_std_var_wilcoxon_leiden1.pdf", dpi=150)
plt.close()

groups = sc_join.uns['rank_genes_groups']['names'].dtype.names

# Combine results for all groups into one DataFrame 
df_all = pd.concat(
    [sc.get.rank_genes_groups_df(sc_join, group=group,pval_cutoff=0.01,log2fc_min=.5).assign(group=group) for group in groups],
    axis=0
)
print(df_all.head())
df_all.to_csv(out_dir + "/rank_genes_groups_wilcoxon_leiden1_lfc0.5.csv", index=False)

sc.AnnData.write_h5ad(sc_join,out_h5ad)


# Ensure AnnData object has 'cluster' and 'sample' in .obs
cluster_col = 'leiden1'
sample_col = 'SampleName'

# Create a contingency table (counts of cells per sample in each cluster)
counts = pd.crosstab(sc_join.obs[cluster_col], sc_join.obs[sample_col])

# Normalize to fraction if you want stacked proportions (optional)
# counts = counts.div(counts.sum(axis=1), axis=0)

# Plot
ax = counts.plot(kind='bar', stacked=True, figsize=(10, 6), colormap='tab20')
# Styling
plt.title('Cluster Composition by Sample')
plt.xlabel('Cluster')
plt.ylabel('Number of Cells')
plt.legend(title='Sample', bbox_to_anchor=(1.05, 1), loc='upper left')
plt.tight_layout()
plt.savefig(out_dir  + "/Cluster_Composition_by_Sample.pdf", dpi=150)
plt.close()


# Ensure AnnData object has 'cluster' and 'sample' in .obs
cluster_col = 'leiden1'
sample_col = 'Cohort'

# Create a contingency table (counts of cells per sample in each cluster)
counts = pd.crosstab(sc_join.obs[cluster_col], sc_join.obs[sample_col])
ax = counts.plot(kind='bar', stacked=True, figsize=(10, 6), colormap='tab20')

# Styling
plt.title('Cluster Composition by Sample')
plt.xlabel('Cluster')
plt.ylabel('Number of Cells')
plt.legend(title='Sample', bbox_to_anchor=(1.05, 1), loc='upper left')
plt.savefig(out_dir  + "/Cluster_leiden1_Composition_by_Cohort.pdf", dpi=150)

plt.tight_layout()
plt.show()
plt.close()
