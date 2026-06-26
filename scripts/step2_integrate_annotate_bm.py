#!/usr/bin/env python3
"""
Step 2-3: scVI integration of BM data + cell type annotation.
- Loads bm_raw_merged.h5ad
- QC: drop high-mt cells & predicted doublets
- scVI integration with sample as batch
- Clustering and UMAP
- Cell type annotation using spleen marker genes + label transfer from spleen
- Key question: does BM have same dead cell cluster (high mt) as spleen?

Output: bm_adata.h5ad (combined BM data after QC + annotation)
"""
import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import warnings, os, gc, time
warnings.filterwarnings("ignore")

sc.settings.verbosity = 1
print("=" * 70)
print("Step 2-3: BM Integration + Annotation")
print("=" * 70, flush=True)

OUTDIR = "/home/raony/bioinfo/osd_crosstissue/polcz_integration"
os.makedirs(OUTDIR, exist_ok=True)
SPLEEN_ADATA = "/home/raony/bioinfo/osd405_analysis/adata_clean.h5ad"

# ============================================================
# 1) Load BM data
# ============================================================
print("\n--- Loading BM raw data ---", flush=True)
a = sc.read_h5ad(os.path.join(OUTDIR, "bm_raw_merged.h5ad"))
print(f"  BM shape: {a.n_obs:,} x {a.n_vars:,}", flush=True)

# ============================================================
# 2) QC: drop high-mt cells + doublets
# ============================================================
print("\n--- QC filtering ---", flush=True)

# Mitochondrial QC
if "pct_counts_mt" not in a.obs.columns:
    a.var["mt"] = a.var_names.str.lower().str.startswith("mt-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None)

print(f"  Median pct_counts_mt: {np.median(a.obs['pct_counts_mt']):.2f}%", flush=True)
print(f"  Cells >10% mt: {(a.obs['pct_counts_mt'] > 10).sum():,} ({(a.obs['pct_counts_mt'] > 10).mean()*100:.1f}%)", flush=True)
print(f"  Cells >20% mt: {(a.obs['pct_counts_mt'] > 20).sum():,} ({(a.obs['pct_counts_mt'] > 20).mean()*100:.1f}%)", flush=True)

# Distribution by sample
mt_high = a.obs["pct_counts_mt"] > 20  # Use 20% as initial threshold - less string than spleen (10%) since BM may have different biology
n_before = a.n_obs
a = a[~mt_high].copy()
print(f"\n  After mt > 20% filter: {a.n_obs:,} cells (dropped {n_before - a.n_obs:,}, {100*(n_before-a.n_obs)/n_before:.1f}%)", flush=True)

# Remove predicted doublets
nd = (a.obs["predicted_doublet"]).sum()
a = a[~a.obs["predicted_doublet"].values].copy()
print(f"  After doublet removal: {a.n_obs:,} cells (removed {nd})", flush=True)

# Normalize and log
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
a.raw = a

# ============================================================
# 3) Identify HVGs - use sample-aware approach
# ============================================================
print("\n--- HVG selection ---", flush=True)
sc.pp.highly_variable_genes(a, flavor="seurat_v3", n_top_genes=5000,
                            batch_key="sample", layer="counts")
n_hvg = int(a.var["highly_variable"].sum())
print(f"  {n_hvg} highly variable genes", flush=True)

# ============================================================
# 4) scVI integration (fast: 50 epochs, PCA-init)
# ============================================================
a_hvg = a[:, a.var["highly_variable"]].copy()
print(f"\n--- scVI integration ({a_hvg.n_vars} HVGs) ---", flush=True)

import scvi
scvi.settings.seed = 0

scvi.model.SCVI.setup_anndata(a_hvg, layer="counts", batch_key="sample")

# Use fewer epochs and smaller network for speed on CPU
model = scvi.model.SCVI(a_hvg, n_latent=30, n_layers=2, n_hidden=128)
print("  Training scVI (CPU, max 50 epochs)...", flush=True)
t0 = time.time()

model.train(
    accelerator="cpu",
    devices=1,
    batch_size=1024,
    early_stopping=True,
    max_epochs=50,
    early_stopping_patience=10,
    enable_progress_bar=False
)

train_time = (time.time() - t0) / 60
n_epochs = len(model.history['elbo_train'])
print(f"  Training done in {train_time:.1f} min ({n_epochs} epochs)", flush=True)

# Get latent representation
Z = model.get_latent_representation()
a.obsm["X_scVI"] = Z

# Check latent dimensionality: active dims
v = Z.var(0)
vmax = v.max()
active = int((v > 0.05 * vmax).sum())
print(f"  Active latent dims (var > 5% max): {active}/30", flush=True)

model.save(os.path.join(OUTDIR, "scvi_model_bm"), overwrite=True)
del a_hvg
gc.collect()

# ============================================================
# 5) UMAP + Leiden clustering
# ============================================================
print("\n--- UMAP + Clustering ---", flush=True)
sc.pp.neighbors(a, use_rep="X_scVI", n_neighbors=15, n_pcs=None)
sc.tl.umap(a, min_dist=0.3)
sc.tl.leiden(a, resolution=1.0, key_added="leiden")

print(f"  Found {a.obs['leiden'].nunique()} clusters", flush=True)

# Save UMAP
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.umap(a, color="leiden", legend_loc="on data", legend_fontsize=6,
           title="BM UMAP - Leiden Clusters", show=False, ax=ax)
plt.tight_layout()
fig.savefig(os.path.join(OUTDIR, "bm_umap_leiden.png"), dpi=150)
plt.close()
print("  Saved bm_umap_leiden.png", flush=True)

# Color by tissue
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.umap(a, color="tissue", title="BM UMAP - Tissue", show=False, ax=ax)
plt.tight_layout()
fig.savefig(os.path.join(OUTDIR, "bm_umap_tissue.png"), dpi=150)
plt.close()

# Color by age and flight
fig, axes = plt.subplots(1, 2, figsize=(16, 7))
sc.pl.umap(a, color="age", title="Age", show=False, ax=axes[0])
sc.pl.umap(a, color="flight", title="Flight", show=False, ax=axes[1])
plt.tight_layout()
fig.savefig(os.path.join(OUTDIR, "bm_umap_conditions.png"), dpi=150)
plt.close()
print("  Saved condition UMAPs", flush=True)

# Check mt distribution per cluster
print("\n--- Mitochondrial percentage per cluster ---", flush=True)
for cl in sorted(a.obs["leiden"].unique(), key=int):
    mask = a.obs["leiden"] == cl
    mt_med = a.obs.loc[mask, "pct_counts_mt"].median()
    mt_high_pct = (a.obs.loc[mask, "pct_counts_mt"] > 20).mean() * 100
    print(f"  Cluster {cl:>2}: {mask.sum():>6} cells, mt_median={mt_med:.1f}%, >20%mt={mt_high_pct:.1f}%")

# ============================================================
# 6) Cell type annotation
# ============================================================
print("\n--- Cell type annotation ---", flush=True)

# 6a) Use spleen marker genes as reference
# Marker genes from step4b_fast.py
marker_genes = {
    "B": ["Cd19", "Ms4a1", "Cd79a", "Pax5"],
    "T_CD4": ["Cd3e", "Cd3d", "Cd4"],
    "T_CD8": ["Cd3e", "Cd3d", "Cd8a", "Cd8b1"],
    "NK": ["Ncr1", "Klrb1c", "Klrk1", "Gzma"],
    "Mono/Macro": ["Cd14", "Fcgr3", "Csf1r", "Adgre1"],
    "DC": ["Flt3", "Irf8", "Clec9a", "Xcr1"],
    "pDC": ["Siglech", "Siglech", "Irf7", "Bst2"],
    "Neutrofilo": ["S100a8", "S100a9", "Csf3r", "Mmp8", "Mmp9"],
    "Eritroide": ["Hba-a1", "Hbb-bt", "Gypa", "Klf1"],
    "Plasma": ["Sdc1", "Xbp1", "Prdm1", "Jchain"],
    "Progenitor": ["Cd34", "Mpo", "Kit", "Adgrl4"],
    "Basofilo": ["Mcpt8", "Cpa3"],
}

# Score all cell types
print("  Scoring marker genes per cluster...", flush=True)
for ct, genes in marker_genes.items():
    valid = [g for g in genes if g in a.var_names]
    if len(valid) < 1:
        print(f"    Skipping {ct}: no valid markers found")
        continue
    sc.tl.score_genes(a, valid, score_name=f"sc::{ct}", 
                      ctrl_size=50, random_state=0)
    print(f"    {ct}: {len(valid)} markers, "
          f"score range [{a.obs[f'sc::{ct}'].min():.3f}, {a.obs[f'sc::{ct}'].max():.3f}]", flush=True)

# Assign cell type by argmax of scores
score_cols = [f"sc::{ct}" for ct in marker_genes.keys() 
              if f"sc::{ct}" in a.obs.columns]
score_matrix = a.obs[score_cols].values
cell_types = [c.replace("sc::", "") for c in score_cols]
a.obs["cell_type"] = [cell_types[i] for i in np.argmax(score_matrix, axis=1)]

print("\n  Cell type distribution (scoring-based):", flush=True)
for ct, n in a.obs["cell_type"].value_counts().items():
    print(f"    {ct:<20} {n:>6} cells")

# 6b) Also try label transfer from spleen clean data
print("\n  Attempting label transfer from spleen...", flush=True)
try:
    spleen = sc.read_h5ad(SPLEEN_ADATA)
    print(f"  Spleen: {spleen.n_obs:,} cells", flush=True)
    
    # Subset to common HVGs
    common_genes_spleen = spleen.var_names.intersection(a.var_names)
    print(f"  Common genes: {len(common_genes_spleen):,}", flush=True)
    
    # Use a subset of spleen cells for reference (sample 20000 max)
    if spleen.n_obs > 20000:
        np.random.seed(0)
        ref_idx = np.random.choice(spleen.n_obs, 20000, replace=False)
        spleen_ref = spleen[ref_idx, common_genes_spleen].copy()
    else:
        spleen_ref = spleen[:, common_genes_spleen].copy()
    
    bm_query = a[:, common_genes_spleen].copy()
    
    # PCA on reference
    sc.tl.pca(spleen_ref, n_comps=50, svd_solver="arpack")
    
    # Find neighbors and map query
    sc.pp.neighbors(spleen_ref, n_neighbors=15, n_pcs=30)
    
    # scVI-based label transfer would be ideal, but use nearest-centroid PCA mapping
    # Project query onto reference PCA
    bm_pca = sc.tl.pca(bm_query, n_comps=50)
    # Simple approach: use reference UMAP + knn classifier
    from sklearn.neighbors import KNeighborsClassifier
    
    X_ref = spleen_ref.obsm["X_pca"][:, :30]
    y_ref = spleen_ref.obs["cell_type"].values
    
    X_query = bm_query.obsm["X_pca"][:, :30]
    
    knn = KNeighborsClassifier(n_neighbors=15, metric="cosine")
    knn.fit(X_ref, y_ref)
    pred_labels = knn.predict(X_query)
    pred_probs = knn.predict_proba(X_query).max(axis=1)
    
    a.obs["cell_type_transfer"] = pred_labels
    a.obs["cell_type_transfer_conf"] = pred_probs
    a.obs["cell_type_transfer_conf"].fillna(0, inplace=True)
    
    print(f"  Label transfer complete. Confidence: median={np.median(pred_probs):.2f}", flush=True)
    print("\n  Predicted cell types (label transfer):", flush=True)
    for ct, n in a.obs["cell_type_transfer"].value_counts().head(15).items():
        print(f"    {ct:<20} {n:>6} cells")
    
    # Use label transfer as primary annotation when confidence > 0.5
    high_conf = a.obs["cell_type_transfer_conf"] > 0.5
    n_high = high_conf.sum()
    a.obs["cell_type"] = a.obs["cell_type_transfer"]
    print(f"\n  Using label transfer for {n_high}/{a.n_obs} cells (conf>0.5)", flush=True)
    
    del spleen, spleen_ref, bm_query
    gc.collect()
    
except Exception as e:
    print(f"  Label transfer failed: {e}", flush=True)
    print("  Using scoring-based annotation", flush=True)

# Final cell type summary
print("\n--- Final Cell Type Distribution ---", flush=True)
ct_dist = a.obs["cell_type"].value_counts()
for ct, n in ct_dist.items():
    print(f"  {ct:<20} {n:>6} ({100*n/a.n_obs:.1f}%)", flush=True)

# ============================================================
# 7) Check for dead-cell clusters (high mt)
# ============================================================
print("\n--- Dead cell cluster analysis ---", flush=True)
high_mt_threshold = 20  # BM cells tolerate more mt
for cl in sorted(a.obs["leiden"].unique(), key=int):
    mask = a.obs["leiden"] == cl
    n_cells = mask.sum()
    mt_med = a.obs.loc[mask, "pct_counts_mt"].median()
    mt_high_pct = (a.obs.loc[mask, "pct_counts_mt"] > high_mt_threshold).mean() * 100
    ct = a.obs.loc[mask, "cell_type"].iloc[0]
    if mt_high_pct > 10:
        print(f"  ⚠ Cluster {cl:>2}: {n_cells:>6} cells, mt_med={mt_med:.1f}%, "
              f">{high_mt_threshold}%mt={mt_high_pct:.1f}%, label={ct}")

# Plot UMAP colored by %mt
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.umap(a, color="pct_counts_mt", vmax=20, 
           title="BM UMAP - % Mitochondrial", show=False, ax=ax)
plt.tight_layout()
fig.savefig(os.path.join(OUTDIR, "bm_umap_pct_mt.png"), dpi=150)
plt.close()

# ============================================================
# 8) Save processed BM data
# ============================================================
outpath = os.path.join(OUTDIR, "bm_adata.h5ad")
a.write(outpath)
print(f"\nSaved BM annotated data: {outpath}", flush=True)
print(f"  Shape: {a.n_obs:,} x {a.n_vars:,}", flush=True)
print("Done with Step 2-3.", flush=True)
