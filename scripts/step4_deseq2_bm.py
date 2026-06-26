#!/usr/bin/env python3
"""
Step 4: DESeq2 on BM pseudobulk.
Design: ~ age + flight
For each cell type with enough cells, test AGE and FLIGHT contrasts.
Key question: Is the interferon aging decline replicated in BM B cells?
"""
import scanpy as sc
import numpy as np
import pandas as pd
import scipy.sparse as sp
import warnings, os, gc
warnings.filterwarnings("ignore")
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

print("=" * 70)
print("Step 4: Pseudobulk DESeq2 on BM")
print("=" * 70, flush=True)

OUTDIR = "/home/raony/bioinfo/osd_crosstissue/polcz_integration"
os.makedirs(OUTDIR, exist_ok=True)

# Load BM adata
print("\nLoading BM adata...", flush=True)
a = sc.read_h5ad(os.path.join(OUTDIR, "bm_adata.h5ad"))
print(f"  Shape: {a.n_obs:,} x {a.n_vars:,}", flush=True)
print(f"  Cell types: {a.obs['cell_type'].value_counts().to_string()}", flush=True)

# Create unique sample IDs by combining sample and tissue
# This avoids the problem of sample names (e.g., FO16) appearing in both Femur_BM and Humerus_BM
# Reset dtypes for string concatenation
a.obs["sample_str"] = a.obs["sample"].astype(str)
a.obs["tissue_str"] = a.obs["tissue"].astype(str)
a.obs["sample_unique"] = a.obs["sample_str"] + "_" + a.obs["tissue_str"]

# Prepare metadata with unique sample IDs
meta_cols = ["sample_unique", "sample", "flight", "age", "grp", "tissue"]
smeta = a.obs[meta_cols].drop_duplicates().set_index("sample_unique")
print("\nSamples:", flush=True)
print(smeta[["flight", "age", "tissue"]].to_string(), flush=True)

counts = a.layers["counts"]
if not sp.issparse(counts):
    counts = sp.csr_matrix(counts)
genes = a.var_names.to_numpy()

# Get cell types with enough cells
cell_types = a.obs["cell_type"].value_counts()
cts_to_test = [ct for ct, n in cell_types.items() if n >= 500]
print(f"\nTesting {len(cts_to_test)} cell types (>=500 cells): {cts_to_test}", flush=True)

def pseudobulk(adata_idx, adata, counts_mat, gene_names):
    """Sum raw counts per sample for given cell mask. Uses sample_unique as key."""
    sub = adata[adata_idx]
    sc_counts = counts_mat[adata_idx]
    # Use sample_unique to avoid name collisions across tissues
    sample_keys = sorted(sub.obs["sample_unique"].unique())
    df = pd.DataFrame(
        index=sample_keys,
        columns=gene_names,
        dtype=np.int64,
    )
    for s in df.index:
        m = (sub.obs["sample_unique"] == s).to_numpy()
        df.loc[s] = np.asarray(sc_counts[m].sum(axis=0)).ravel()
    return df.astype(np.int64)

def filter_genes(pb, min_count=10, min_samples=4):
    keep = (pb >= min_count).sum(axis=0) >= min_samples
    return pb.loc[:, keep]

def run_de(pb, meta, design, contrast, tag, cell_type):
    """Run DESeq2 on pseudobulk. Use sample_unique as index."""
    common = [s for s in pb.index if s in meta.index]
    pb = pb.loc[common]
    md = meta.loc[common].copy()
    
    print(f"  {tag}: {pb.shape[0]} samples, {pb.shape[1]} genes", flush=True)
    
    if pb.shape[0] < 4:
        print(f"  Skipping {tag}: too few samples ({pb.shape[0]})", flush=True)
        return None
    
    # Check that both levels of the contrast exist
    contrast_var = contrast[0]
    if contrast_var == "age":
        levels = md["age"].unique()
    else:
        levels = md["flight"].unique()
    
    if len(levels) < 2:
        print(f"  Skipping {tag}: only 1 level for {contrast_var}", flush=True)
        return None
    
    try:
        dds = DeseqDataSet(counts=pb, metadata=md, design=design, quiet=True)
        dds.deseq2()
        st = DeseqStats(dds, contrast=contrast, quiet=True)
        st.summary()
        
        # Save
        if st.results_df is not None and not st.results_df.empty:
            safe_ct = cell_type.replace("/", "_").replace(" ", "_")
            outpath = os.path.join(OUTDIR, f"de2_BM_{safe_ct}_{tag}.csv")
            st.results_df.to_csv(outpath)
            n_sig = (st.results_df["padj"].dropna() < 0.05).sum()
            print(f"  Saved {outpath} ({n_sig} sig genes, padj<0.05)", flush=True)
            return st.results_df
    except Exception as e:
        print(f"  DESeq2 failed for {tag}: {e}", flush=True)
    return None

# Standard design
design_fml = "~ age + flight"

# Run for each cell type
results = {}
for ct in cts_to_test:
    print(f"\n{'='*50}", flush=True)
    print(f"Cell type: {ct}", flush=True)
    print(f"{'='*50}", flush=True)
    
    mask = (a.obs["cell_type"] == ct).values
    n_cells = mask.sum()
    print(f"  {n_cells:,} cells", flush=True)
    
    pb = pseudobulk(mask, a, counts, genes)
    print(f"  Pseudobulk: {pb.shape[0]} samples x {pb.shape[1]} genes", flush=True)
    
    pb = filter_genes(pb, min_count=10, min_samples=4)
    
    # Age contrast (reference: "YNG")
    res_age = run_de(pb, smeta, design_fml, ["age", "OLD", "YNG"], "AGE", ct)
    if res_age is not None:
        results[f"{ct}_AGE"] = res_age
    
    # Flight contrast (reference: "GC")
    res_flight = run_de(pb, smeta, design_fml, ["flight", "FLT", "GC"], "FLIGHT", ct)
    if res_flight is not None:
        results[f"{ct}_FLIGHT"] = res_flight
    
    gc.collect()

# Summary table
print("\n\n=== DESeq2 Summary ===", flush=True)
print(f"{'Cell Type':<20} {'Contrast':<10} {'Sig Genes (p<0.05)':<20} {'Total Tested':<15}", flush=True)
print("-" * 65, flush=True)
for ct in cts_to_test:
    for contrast in ["AGE", "FLIGHT"]:
        key = f"{ct}_{contrast}"
        if key in results:
            n_sig = (results[key]["padj"].dropna() < 0.05).sum()
            n_total = len(results[key])
            print(f"{ct:<20} {contrast:<10} {n_sig:<20} {n_total:<15}", flush=True)

print("\nDone with Step 4.", flush=True)
