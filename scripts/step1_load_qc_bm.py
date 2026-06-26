#!/usr/bin/env python3
"""
Step 1: Load and QC Bone Marrow data (OSD-402 Femur, OSD-403 Humerus).
Extracts filtered matrices, computes QC metrics, merges all 32 samples.
Uses batched concat to avoid OOM on 32 x 56K gene join.
"""
import scanpy as sc
import anndata as ad
import numpy as np
import scipy.io, scipy.sparse as sp
import glob, os, sys, zipfile, tempfile, warnings, gc
warnings.filterwarnings("ignore")

sc.settings.verbosity = 1
print("=" * 70)
print("Step 1: Load QC Bone Marrow Data (OSD-402 Femur + OSD-403 Humerus)")
print("=" * 70, flush=True)

OUTDIR = "/home/raony/bioinfo/osd_crosstissue/polcz_integration"
os.makedirs(OUTDIR, exist_ok=True)

def load_from_zip(zip_path, tissue):
    """Load filtered matrix from cellranger zip, return AnnData with metadata."""
    base = os.path.basename(zip_path).replace("_Gene.zip", "")
    # Parse sample info from filename
    parts = base.split("_")
    sample_id = parts[-1]
    flight_str = "FLT" if "FLT" in parts else "GC"
    age_str = "OLD" if "OLD" in parts else "YNG"
    
    with zipfile.ZipFile(zip_path, 'r') as z:
        inner_dirs = set()
        for name in z.namelist():
            parts_n = name.split("/")
            if len(parts_n) >= 2 and parts_n[0]:
                inner_dirs.add(parts_n[0])
        inner = inner_dirs.pop() if inner_dirs else None
        if inner is None:
            raise ValueError(f"No inner dir in {zip_path}")
        
        mtx_path = f"{inner}/filtered/matrix.mtx"
        barcodes_path = f"{inner}/filtered/barcodes.tsv"
        features_path = f"{inner}/filtered/features.tsv"
        
        tmpdir = tempfile.mkdtemp()
        z.extract(mtx_path, tmpdir)
        z.extract(barcodes_path, tmpdir)
        z.extract(features_path, tmpdir)
        
        full_mtx = os.path.join(tmpdir, mtx_path)
        full_barcodes = os.path.join(tmpdir, barcodes_path)
        full_features = os.path.join(tmpdir, features_path)
        
        X = scipy.io.mmread(full_mtx).tocsr()
        bcs = [l.strip() for l in open(full_barcodes)]
        feats_lines = [l.rstrip("\n").split("\t") for l in open(full_features)]
        
        for f in [full_mtx, full_barcodes, full_features]:
            os.remove(f)
        tmp_inner = os.path.join(tmpdir, inner, "filtered")
        os.rmdir(tmp_inner)
        os.rmdir(os.path.join(tmpdir, inner))
        os.rmdir(tmpdir)
        
        genes = [f[1] if len(f) > 1 else f[0] for f in feats_lines]
        
        adata = ad.AnnData(X.T.tocsr())
        adata.var_names = genes
        adata.var_names_make_unique()
        adata.obs_names = [f"{sample_id}_{b}" for b in bcs]
        adata.obs["sample"] = sample_id
        adata.obs["tissue"] = tissue
        adata.obs["flight"] = flight_str
        adata.obs["age"] = age_str
        adata.obs["grp"] = "Voo" if flight_str == "FLT" else "Solo"
        adata.obs["cond"] = age_str + "_" + flight_str
        
    return adata

# ============================================================
# Load all samples efficiently — batch concat by tissue
# ============================================================
BASE_402 = "/home/raony/bioinfo/osd_crosstissue/402"
BASE_403 = "/home/raony/bioinfo/osd_crosstissue/403"

def load_samples_batched(zip_dir, tissue, batch_size=4):
    """Load zip files in batches, concat each batch, then concat batches."""
    zips = sorted(glob.glob(os.path.join(zip_dir, "*_Gene.zip")))
    print(f"  Found {len(zips)} zip files ({tissue})", flush=True)
    
    batches = []
    for i in range(0, len(zips), batch_size):
        batch_zips = zips[i:i+batch_size]
        batch_adatas = []
        for zf in batch_zips:
            sid = os.path.basename(zf).split("_")[-1].replace("_Gene.zip","")
            print(f"    Loading {sid}...", end=" ", flush=True)
            a = load_from_zip(zf, tissue)
            print(f"({a.n_obs:,} cells, {a.n_vars:,} genes)", flush=True)
            batch_adatas.append(a)
        
        batch_concat = ad.concat(batch_adatas, index_unique=None)
        print(f"    Batch {i//batch_size+1}: {batch_concat.n_obs:,} cells, {batch_concat.n_vars:,} genes", flush=True)
        batches.append(batch_concat)
        del batch_adatas
        gc.collect()
    
    # Now concat batches (they should share the same genes)
    print(f"  Concatenating {len(batches)} batches...", end=" ", flush=True)
    combined = ad.concat(batches, index_unique=None)
    print(f"{combined.n_obs:,} cells x {combined.n_vars:,} genes", flush=True)
    return combined

print("\nLoading Femur BM (OSD-402)...", flush=True)
femur = load_samples_batched(BASE_402, "Femur_BM", batch_size=8)
print(f"  Femur BM: {femur.n_obs:,} cells", flush=True)

print("\nLoading Humerus BM (OSD-403)...", flush=True)
humerus = load_samples_batched(BASE_403, "Humerus_BM", batch_size=8)
print(f"  Humerus BM: {humerus.n_obs:,} cells", flush=True)

# Intersect genes between femur and humerus
# Both should be cellranger output with same reference, but let's verify
common_genes = femur.var_names.intersection(humerus.var_names)
print(f"\nCommon genes: {len(common_genes):,} (femur: {femur.n_vars:,}, humerus: {humerus.n_vars:,})", flush=True)

femur = femur[:, common_genes].copy()
humerus = humerus[:, common_genes].copy()
gc.collect()

# Final concat
print("\nConcatenating Femur + Humerus...", flush=True)
all_bm = ad.concat([femur, humerus], index_unique=None)
all_bm.layers["counts"] = all_bm.X.copy()
print(f"  Total BM: {all_bm.n_obs:,} cells x {all_bm.n_vars:,} genes", flush=True)

del femur, humerus
gc.collect()

# Sample distribution
print("\nSamples per tissue:", flush=True)
for tissue in ["Femur_BM", "Humerus_BM"]:
    mask = all_bm.obs["tissue"] == tissue
    samples_in = all_bm.obs.loc[mask, "sample"].unique()
    print(f"  {tissue}: {mask.sum():,} cells", flush=True)

print("\nCondition distribution:", flush=True)
print(all_bm.obs.groupby(["age", "flight"]).size().to_string(), flush=True)

# ============================================================
# QC Metrics
# ============================================================
print("\n--- Computing QC metrics ---", flush=True)

# Mitochondrial genes
all_bm.var["mt"] = all_bm.var_names.str.lower().str.startswith("mt-")
sc.pp.calculate_qc_metrics(all_bm, qc_vars=["mt"], inplace=True, percent_top=None)

print(f"  Median n_genes_by_counts: {np.median(all_bm.obs['n_genes_by_counts']):.0f}", flush=True)
print(f"  Median total_counts: {np.median(all_bm.obs['total_counts']):.0f}", flush=True)
print(f"  Median pct_counts_mt: {np.median(all_bm.obs['pct_counts_mt']):.1f}%", flush=True)

# Basic gene/cell filter
n0 = all_bm.n_obs
sc.pp.filter_cells(all_bm, min_genes=200)
sc.pp.filter_genes(all_bm, min_cells=3)
print(f"\nAfter filter (min_genes=200, min_cells=3): {all_bm.n_obs:,} cells, {all_bm.n_vars:,} genes", flush=True)

# Doublet detection per sample
import scrublet as scr
all_bm.obs["doublet_score"] = 0.0
all_bm.obs["predicted_doublet"] = False

sample_ids = sorted(all_bm.obs["sample"].unique())
for sid in sample_ids:
    mask = (all_bm.obs["sample"] == sid).values
    sub_X = all_bm[mask].layers["counts"]
    n_cells = sub_X.shape[0]
    if n_cells < 50:
        print(f"  [doublet] {sid}: too few cells ({n_cells}), skipping", flush=True)
        continue
    try:
        s_ = scr.Scrublet(sub_X, expected_doublet_rate=0.06)
        ds, pred = s_.scrub_doublets(min_counts=2, min_cells=3, verbose=False)
        all_bm.obs.loc[mask, "doublet_score"] = ds
        all_bm.obs.loc[mask, "predicted_doublet"] = pred
        n_pred = pred.sum()
        print(f"  [doublet] {sid}: {n_pred}/{n_cells} ({100*n_pred/n_cells:.1f}%) predicted", flush=True)
    except Exception as e:
        print(f"  [doublet] {sid}: failed ({str(e)[:60]}), skipping", flush=True)

nd = int(all_bm.obs["predicted_doublet"].sum())
print(f"\n  Total predicted doublets: {nd} ({100*nd/all_bm.n_obs:.1f}%)", flush=True)

# ============================================================
# Save raw merged
# ============================================================
outpath = os.path.join(OUTDIR, "bm_raw_merged.h5ad")
all_bm.write(outpath)
print(f"\nSaved raw merged BM data: {outpath}", flush=True)
print(f"  Shape: {all_bm.n_obs:,} x {all_bm.n_vars:,}", flush=True)
print("Done with Step 1.", flush=True)
