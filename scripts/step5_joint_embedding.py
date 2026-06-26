#!/usr/bin/env python3
"""
Step 5: Joint Spleen + BM embedding.
Memory-efficient version: only keep necessary data in memory.
- HVG selection on subset of data
- scVI batch correction (batch = tissue)
- Compute joint UMAP
- Visualize key comparisons

Output: joint_adata.h5ad, joint_umap.png
"""
import scanpy as sc
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scvi
import warnings, os, gc, time
warnings.filterwarnings("ignore")

sc.settings.verbosity = 1
print("=" * 70)
print("Step 5: Joint Spleen + BM Embedding (memory-efficient)")
print("=" * 70, flush=True)

OUTDIR = "/home/raony/bioinfo/osd_crosstissue/polcz_integration"
os.makedirs(OUTDIR, exist_ok=True)

# ============================================================
# 1) Load and subset to common genes
# ============================================================
print("\n--- Loading data ---", flush=True)

print("Loading spleen (HVGs only)...", flush=True)
spleen = sc.read_h5ad("/home/raony/bioinfo/osd405_analysis/adata_clean.h5ad")
print(f"  Spleen: {spleen.n_obs:,} x {spleen.n_vars:,}", flush=True)

print("Loading BM...", flush=True)
bm = sc.read_h5ad(os.path.join(OUTDIR, "bm_adata.h5ad"))
print(f"  BM: {bm.n_obs:,} x {bm.n_vars:,}", flush=True)

# ============================================================
# 2) Find common high-variance genes more efficiently
# ============================================================
print("\n--- Finding common HVGs ---", flush=True)

# Get HVGs from each dataset individually
spleen_hvg_genes = set(spleen.var_names[spleen.var["highly_variable"]]) if "highly_variable" in spleen.var.columns else set()
# Find a reasonable subset of common genes — use top 4000 from union
n_top = 4000

# Compute HVGs on each dataset separately, then intersect
# Spleen HVGs (use raw counts via seurat_v3)
if "highly_variable" not in spleen.var.columns:
    sc.pp.normalize_total(spleen, target_sum=1e4)
    sc.pp.log1p(spleen)
    sc.pp.highly_variable_genes(spleen, flavor="seurat_v3", n_top_genes=n_top,
                                batch_key="sample", layer="counts")
    # re-load raw
    del spleen
    gc.collect()
    spleen = sc.read_h5ad("/home/raony/bioinfo/osd405_analysis/adata_clean.h5ad")
    sc.pp.normalize_total(spleen, target_sum=1e4)
    sc.pp.log1p(spleen)
    sc.pp.highly_variable_genes(spleen, flavor="seurat_v3", n_top_genes=n_top,
                                batch_key="sample", layer="counts")

spleen_hvg = set(spleen.var_names[spleen.var["highly_variable"]])
print(f"  Spleen HVGs: {len(spleen_hvg):,}", flush=True)

# BM HVGs (already computed)
bm_hvg = set()
if "highly_variable" in bm.var.columns:
    bm_hvg = set(bm.var_names[bm.var["highly_variable"]])
else:
    sc.pp.normalize_total(bm, target_sum=1e4)
    sc.pp.log1p(bm)
    sc.pp.highly_variable_genes(bm, flavor="seurat_v3", n_top_genes=n_top,
                                batch_key="sample", layer="counts")
    bm_hvg = set(bm.var_names[bm.var["highly_variable"]])
print(f"  BM HVGs: {len(bm_hvg):,}", flush=True)

# Union of HVGs, capped to common genes
common_hvgs = list(spleen_hvg.intersection(bm_hvg))
common_all = list(spleen.var_names.intersection(bm.var_names))
print(f"  Intersecting HVGs: {len(common_hvgs):,}", flush=True)
print(f"  All common genes: {len(common_all):,}", flush=True)

# If too few HVGs intersect, use top common highly-expressed genes instead
if len(common_hvgs) < 2000:
    print("  Too few intersecting HVGs, using common all genes ranked by expression", flush=True)
    # Use a reasonable subset of common genes (top 4000 by mean expression)
    spleen_mean = np.asarray(spleen[:, common_all].X.mean(axis=0)).ravel()
    top_idx = np.argsort(spleen_mean)[::-1][:n_top]
    common_hvgs = [common_all[i] for i in top_idx]
    print(f"  Using top {len(common_hvgs)} expressed genes", flush=True)

del spleen_hvg, bm_hvg
gc.collect()

# ============================================================
# 3) Subset data and concat efficiently
# ============================================================
print("\n--- Subsetting and concatenating ---", flush=True)

# Subset both to just the HVGs
spleen_sub = spleen[:, common_hvgs].copy()
bm_sub = bm[:, common_hvgs].copy()

del spleen, bm
gc.collect()

print(f"  Spleen subset: {spleen_sub.n_obs:,} x {spleen_sub.n_vars:,}", flush=True)
print(f"  BM subset: {bm_sub.n_obs:,} x {bm_sub.n_vars:,}", flush=True)

# Add metadata
spleen_sub.obs["dataset"] = "Spleen"
spleen_sub.obs["tissue"] = "Spleen"
bm_sub.obs["dataset"] = "BM"

# Concatenate
joint = ad.concat([spleen_sub, bm_sub], index_unique=None)
joint.layers["counts"] = joint.X.copy()
print(f"  Joint shape: {joint.n_obs:,} x {joint.n_vars:,}", flush=True)

del spleen_sub, bm_sub
gc.collect()

# ============================================================
# 4) Find common samples across spleen and BM for comparison
# ============================================================
# All 16 spleen samples are a subset of the 32 BM samples (same animal IDs)
# Spleen has: FO16, FO19, FO20, FO4, FY11, FY14, FY15, FY9, GO14, GO16, GO19, GO20, GY10, GY4, GY6, GY9
# BM has: FO16, FO19, FO1, FO4, FY11, FY14, FY6, FY9, GO11, GO14, GO16, GO19, GY1, GY4, GY6, GY9

# ============================================================
# 5) PCA + Harmony integration (faster than scVI)
# ============================================================
print(f"\n--- Integration (scVI on {joint.n_vars} genes) ---", flush=True)

# Normalize
sc.pp.normalize_total(joint, target_sum=1e4)
sc.pp.log1p(joint)

# Since scVI would be slow on CPU for 257K cells, use PCA + MNN / Harmony approach
# Actually scVI with batch_key="dataset" is ideal — let's use it but with small net
print("  Setting up scVI with batch_key=dataset...", flush=True)
scvi.settings.seed = 0
scvi.model.SCVI.setup_anndata(joint, layer="counts", batch_key="dataset")

model = scvi.model.SCVI(joint, n_latent=20, n_layers=1, n_hidden=64)
print("  Training scVI (CPU, max 30 epochs, small network)...", flush=True)
t0 = time.time()

model.train(
    accelerator="cpu",
    devices=1,
    batch_size=4096,
    early_stopping=True,
    max_epochs=30,
    early_stopping_patience=8,
    enable_progress_bar=False
)

train_time = (time.time() - t0) / 60
n_epochs = len(model.history['elbo_train'])
print(f"  Training done in {train_time:.1f} min ({n_epochs} epochs)", flush=True)

Z = model.get_latent_representation()
joint.obsm["X_scVI"] = Z

model.save(os.path.join(OUTDIR, "scvi_model_joint"), overwrite=True)

# Clean up
del Z
gc.collect()

# ============================================================
# 6) UMAP
# ============================================================
print("\n--- Joint UMAP ---", flush=True)
sc.pp.neighbors(joint, use_rep="X_scVI", n_neighbors=15)
sc.tl.umap(joint, min_dist=0.3)

# ============================================================
# 7) Visualizations
# ============================================================
print("\n--- Generating UMAP plots ---", flush=True)

# Dataset (Spleen vs BM)
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.umap(joint, color="dataset", title="Joint UMAP - Dataset",
           show=False, ax=ax, palette={"Spleen": "#1f77b4", "BM": "#ff7f0e"})
plt.tight_layout()
fig.savefig(os.path.join(OUTDIR, "joint_umap_dataset.png"), dpi=150)
plt.close()
print("  Saved joint_umap_dataset.png", flush=True)

# Tissue (Spleen, Femur_BM, Humerus_BM)
fig, ax = plt.subplots(figsize=(10, 8))
sc.pl.umap(joint, color="tissue", title="Joint UMAP - Tissue Source",
           show=False, ax=ax, palette={"Spleen": "#1f77b4", "Femur_BM": "#ff7f0e", "Humerus_BM": "#2ca02c"})
plt.tight_layout()
fig.savefig(os.path.join(OUTDIR, "joint_umap.png"), dpi=150)
plt.close()
print("  Saved joint_umap.png", flush=True)

# Conditions
fig, axes = plt.subplots(1, 3, figsize=(20, 7))
# Age
sc.pl.umap(joint, color="age", title="Age", show=False, ax=axes[0])
# Flight
sc.pl.umap(joint, color="flight", title="Flight", show=False, ax=axes[1])
# Cell type (use scoring-based for now)
sc.pl.umap(joint, color="cell_type", title="Cell Type", show=False, ax=axes[2],
           legend_loc="on data", legend_fontsize=5)
plt.tight_layout()
fig.savefig(os.path.join(OUTDIR, "joint_umap_conditions.png"), dpi=150)
plt.close()
print("  Saved condition UMAPs", flush=True)

# ============================================================
# 8) Save
# ============================================================
# Remove raw and large layers to reduce output size
if "raw" in joint.__dict__ and joint.raw is not None:
    joint.raw = None
gc.collect()

print("\n--- Saving joint adata ---", flush=True)
joint.write_h5ad(os.path.join(OUTDIR, "joint_adata.h5ad"), compression="gzip")
print(f"  Saved joint_adata.h5ad ({joint.n_obs:,} x {joint.n_vars:,})", flush=True)

print(f"\nTotal cells: {joint.n_obs:,}", flush=True)
for ds in ["Spleen", "BM"]:
    n = (joint.obs["dataset"] == ds).sum()
    print(f"  {ds}: {n:,} cells", flush=True)
print("Done with Step 5.", flush=True)
