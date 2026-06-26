#!/usr/bin/env python3
"""
Step 6: Module scores across all three tissues (Spleen, Femur BM, Humerus BM)
- Interferon module
- SenMayo module (senescence)
- Cell cycle module
- Inflammatory module
Compare age and flight effects across tissues and cell types.
"""
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import ttest_ind
import warnings, os, gc
warnings.filterwarnings("ignore")

sc.settings.verbosity = 1
print("=" * 70)
print("Step 6: Module Scores Across Tissues")
print("=" * 70, flush=True)

OUTDIR = "/home/raony/bioinfo/osd_crosstissue/polcz_integration"
os.makedirs(OUTDIR, exist_ok=True)

# Load data
print("\nLoading joint adata...", flush=True)
joint = sc.read_h5ad(os.path.join(OUTDIR, "joint_adata.h5ad"))
print(f"  Shape: {joint.n_obs:,} x {joint.n_vars:,}", flush=True)

# Also load BM separately for deeper analysis
print("Loading BM adata...", flush=True)
bm = sc.read_h5ad(os.path.join(OUTDIR, "bm_adata.h5ad"))
print(f"  BM shape: {bm.n_obs:,} x {bm.n_vars:,}", flush=True)

# ============================================================
# Define gene modules
# ============================================================
print("\n--- Defining gene modules ---", flush=True)

interferon_genes = [
    "Irf7", "Ifit1", "Ifit2", "Ifit3", "Mx1", "Mx2", "Oas1a", "Oas2", "Oasl1",
    "Oasl2", "Isg15", "Ifi27", "Ifi35", "Ifi44", "Ifi47", "Ifitm1", "Ifitm2",
    "Ifitm3", "Bst2", "Rnasel", "Stat1", "Stat2", "Jak1", "Jak2", "Tyk2",
    "Irf9", "Psme1", "Psme2", "Ube2l6", "Parp9", "Parp12", "Parp14", "Pml",
    "Sp100", "Trim21", "Trim25", "Trim56", "Herc5", "Herc6", "Usp18",
    "Eif2ak2", "Adar", "Mda5", "Ddx58", "Nlrc5", "Tap1", "Tap2", "B2m",
    "Ctsb", "Ctsl", "Cxc110", "Ccl5", "Ccl2", "Samhd1", "Aim2",
    # Mouse-specific
    "Gbp2", "Gbp3", "Gbp5", "Gbp7", "Iigp1", "Irgm1", "Irgm2",
]

senmayo_genes = [
    "Cdkn1a", "Cdkn2a", "Gadd45a", "Gadd45b", "Gadd45g", "Glb1",
    "Smpd3", "Serpine1", "Pai1", "Plat", "Il6", "Ccl2", "Cxcl1",
    "Cxcl2", "Cxcl10", "Csf1", "Csf2", "Csf3", "Tnf", "Tnfrsf1a",
    "Il1a", "Il1b", "Il2", "Mmp3", "Mmp9", "Mmp12", "Mmp13",
    "Col1a1", "Col3a1", "Timp1", "Timp2", "Fn1", "Loxl1", "Loxl2",
    "Ctsb", "Ctsd", "Ctss", "Ctsl", "Igfbp2", "Igfbp3", "Igfbp4",
    "Igfbp5", "Igfbp6", "Igfbp7", "Tgfb1", "Tgfb2", "Tgfb3",
    "Tnfrsf10b", "Fas", "Casp3", "Bax", "Bcl2", "Hmgb1", "Hmga1",
    "Ifng", "Mif", "S100a8", "S100a9", "Vim", "Cdkn2b",
    # Additional from SenMayo mouse panel
    "Cdkn1b", "Ccnd1", "Ccne1", "Ccnb1", "Plau", "Plg", "Ctgf",
    "Ptgs2", "Nfkb1", "Rela", "Nfkbia", "Hmox1", "Sod1", "Sod2",
    "Cat", "Gpx1", "Txn1", "Gclc", "Gclm", "Tnfrsf1b",
]

inflammatory_genes = [
    "Il1b", "Il6", "Tnf", "Ccl2", "Ccl3", "Ccl4", "Ccl5", "Cxcl1",
    "Cxcl2", "Cxcl10", "Nfkb1", "Rela", "Relb", "Nfkbia", "Nfkb2",
    "Cxcr4", "Ccr1", "Ccr2", "Ifng", "Il12a", "Il12b", "Il18",
    "Ptgs2", "Ptger4", "Alox5", "Alox12", "Hmgb1", "S100a8", "S100a9",
    "Myd88", "Ticam1", "Ticam2", "Traf6", "Irak1", "Irak4",
    "Tlr1", "Tlr2", "Tlr4", "Tlr6", "Tlr7", "Tlr8", "Tlr9",
]

cell_cycle_genes = [
    "Mki67", "Top2a", "Pcna", "Ccna2", "Ccnb1", "Ccnb2", "Ccnd1",
    "Ccne1", "Cdk1", "Cdk2", "Cdk4", "Cdk6", "Cdkn1a", "Cdkn1b",
    "Cdkn2a", "Cdkn2d", "Rbl1", "Rbl2", "E2f1", "E2f2", "E2f3",
    "Mcm2", "Mcm3", "Mcm4", "Mcm5", "Mcm6", "Mcm7",
    "Tyms", "Rrm1", "Rrm2", "Hist1h4c", "Hist1h2bc",
    "Birc5", "Aurka", "Aurkb", "Plk1", "Cenpa", "Cenpe",
    "Kif11", "Kif14", "Kif20a", "Kif23", "Kif2c",
    "Ube2c", "Cdc20", "Cdc25c", "Cdc45", "Cdt1", "Gmnn",
]

modules = {
    "Interferon": interferon_genes,
    "SenMayo": senmayo_genes,
    "Inflammatory": inflammatory_genes,
    "Cell_Cycle": cell_cycle_genes,
}

# ============================================================
# Score modules on joint data + BM data
# ============================================================
print("\n--- Scoring modules ---", flush=True)

# Score on joint
for mod_name, mod_genes in modules.items():
    valid = [g for g in mod_genes if g in joint.var_names]
    print(f"  {mod_name}: {len(valid)}/{len(mod_genes)} genes available in joint", flush=True)
    if len(valid) >= 5:
        sc.tl.score_genes(joint, valid, score_name=f"module::{mod_name}",
                          ctrl_size=50, random_state=0)

# Score on BM separately for cell-type level analysis
for mod_name, mod_genes in modules.items():
    valid = [g for g in mod_genes if g in bm.var_names]
    print(f"  {mod_name}: {len(valid)}/{len(mod_genes)} genes available in BM", flush=True)
    if len(valid) >= 5:
        sc.tl.score_genes(bm, valid, score_name=f"module::{mod_name}",
                          ctrl_size=50, random_state=0)

# ============================================================
# Generate UMAPs with module scores
# ============================================================
print("\n--- Module score UMAPs ---", flush=True)

for mod_name in modules.keys():
    score_key = f"module::{mod_name}"
    if score_key not in joint.obs.columns:
        continue
    fig, ax = plt.subplots(figsize=(10, 8))
    sc.pl.umap(joint, color=score_key, cmap="RdYlBu_r",
               title=f"Joint UMAP - {mod_name}", show=False, ax=ax)
    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, f"joint_umap_{mod_name}.png"), dpi=150)
    plt.close()
    print(f"  Saved joint_umap_{mod_name}.png", flush=True)

# ============================================================
# Module scores per cell type per condition
# ============================================================
print("\n--- Module scores by cell type and condition ---", flush=True)

# Use BM data for cell-type level analysis
# Ensure age and flight columns exist
bm.obs["age_num"] = (bm.obs["age"] == "OLD").astype(int)
bm.obs["flight_num"] = (bm.obs["flight"] == "FLT").astype(int)

results_rows = []
for ct in bm.obs["cell_type"].unique():
    ct_mask = bm.obs["cell_type"] == ct
    n_cells = ct_mask.sum()
    if n_cells < 100:
        continue
    
    for mod_name in modules.keys():
        score_key = f"module::{mod_name}"
        if score_key not in bm.obs.columns:
            continue
        
        scores = bm.obs.loc[ct_mask, score_key].values
        ages = bm.obs.loc[ct_mask, "age"].values
        flights = bm.obs.loc[ct_mask, "flight"].values
        tissues = bm.obs.loc[ct_mask, "tissue"].values
        
        # Per-condition means
        young_flt = scores[(ages == "YNG") & (flights == "FLT")]
        young_gc = scores[(ages == "YNG") & (flights == "GC")]
        old_flt = scores[(ages == "OLD") & (flights == "FLT")]
        old_gc = scores[(ages == "OLD") & (flights == "GC")]
        
        # Age effect test (OLD vs YNG, within GC)
        if len(old_gc) > 10 and len(young_gc) > 10:
            t_age, p_age = ttest_ind(old_gc, young_gc, equal_var=False)
        else:
            t_age, p_age = 0, 1.0
        
        # Flight effect test (FLT vs GC, within YNG)
        if len(young_flt) > 10 and len(young_gc) > 10:
            t_flt, p_flt = ttest_ind(young_flt, young_gc, equal_var=False)
        else:
            t_flt, p_flt = 0, 1.0
        
        # Flight effect in old
        if len(old_flt) > 10 and len(old_gc) > 10:
            t_flt_old, p_flt_old = ttest_ind(old_flt, old_gc, equal_var=False)
        else:
            t_flt_old, p_flt_old = 0, 1.0
        
        # Interaction: (OldFlight - OldGC) - (YoungFlight - YoungGC)
        if len(old_flt) > 5 and len(old_gc) > 5 and len(young_flt) > 5 and len(young_gc) > 5:
            interaction = (old_flt.mean() - old_gc.mean()) - (young_flt.mean() - young_gc.mean())
        else:
            interaction = 0
        
        # Per tissue
        for tissue in ["Femur_BM", "Humerus_BM"]:
            t_mask = tissues == tissue
            t_scores = scores[t_mask]
            t_ages = ages[t_mask]
            t_flights = flights[t_mask]
            
            y_flt = t_scores[(t_ages == "YNG") & (t_flights == "FLT")]
            y_gc = t_scores[(t_ages == "YNG") & (t_flights == "GC")]
            o_flt = t_scores[(t_ages == "OLD") & (t_flights == "FLT")]
            o_gc = t_scores[(t_ages == "OLD") & (t_flights == "GC")]
            
            results_rows.append({
                "tissue": tissue,
                "cell_type": ct,
                "module": mod_name,
                "n_cells": n_cells,
                "YNG_GC_mean": y_gc.mean() if len(y_gc) > 0 else np.nan,
                "YNG_FLT_mean": y_flt.mean() if len(y_flt) > 0 else np.nan,
                "OLD_GC_mean": o_gc.mean() if len(o_gc) > 0 else np.nan,
                "OLD_FLT_mean": o_flt.mean() if len(o_flt) > 0 else np.nan,
                "age_effect_GC": (o_gc.mean() - y_gc.mean()) if len(o_gc) > 0 and len(y_gc) > 0 else np.nan,
                "flight_effect_YNG": (y_flt.mean() - y_gc.mean()) if len(y_flt) > 0 and len(y_gc) > 0 else np.nan,
                "age_pval": p_age,
                "flight_pval_YNG": p_flt,
                "interaction": interaction,
            })
        
        # Also overall BM
        results_rows.append({
            "tissue": "BM_All",
            "cell_type": ct,
            "module": mod_name,
            "n_cells": n_cells,
            "YNG_GC_mean": young_gc.mean() if len(young_gc) > 0 else np.nan,
            "YNG_FLT_mean": young_flt.mean() if len(young_flt) > 0 else np.nan,
            "OLD_GC_mean": old_gc.mean() if len(old_gc) > 0 else np.nan,
            "OLD_FLT_mean": old_flt.mean() if len(old_flt) > 0 else np.nan,
            "age_effect_GC": (old_gc.mean() - young_gc.mean()) if len(old_gc) > 0 and len(young_gc) > 0 else np.nan,
            "flight_effect_YNG": (young_flt.mean() - young_gc.mean()) if len(young_flt) > 0 and len(young_gc) > 0 else np.nan,
            "age_pval": p_age,
            "flight_pval_YNG": p_flt,
            "interaction": interaction,
        })

results_df = pd.DataFrame(results_rows)
results_df.to_csv(os.path.join(OUTDIR, "bm_results.csv"), index=False)
print(f"\nSaved bm_results.csv ({len(results_df)} rows)", flush=True)

# ============================================================
# Interferon comparison: spleen + BM
# ============================================================
print("\n--- Interferon comparison across tissues ---", flush=True)

# Score interferon on joint which has both spleen and BM
if "module::Interferon" in joint.obs.columns:
    # Per-tissue per-condition per-cell-type means
    if "cell_type" in joint.obs.columns:
        ct_col = "cell_type"
    elif "cell_type_original" in joint.obs.columns:
        ct_col = "cell_type_original"
    else:
        print("  No cell_type column found in joint")
        ct_col = None
    
    if ct_col:
        tissue_ct_means = joint.obs.groupby(
            ["dataset", ct_col, "age", "flight"]
        )["module::Interferon"].agg(["mean", "std", "count"]).reset_index()
        
        tissue_ct_means.columns = ["dataset", "cell_type", "age", "flight", "mean", "std", "count"]
    
    # Save
    tissue_ct_means.to_csv(os.path.join(OUTDIR, "interferon_by_tissue_celltype.csv"), index=False)
    
    # Plot: Interferon by cell type for key cell types (B, Mono/Macro, T CD4)
    key_cts = ["B", "Mono/Macro", "T CD4", "Neutrofilo"]
    
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    axes = axes.ravel()
    conditions = ["YNG+GC", "YNG+FLT", "OLD+GC", "OLD+FLT"]
    
    for i, ct in enumerate(key_cts):
        if i >= len(axes):
            break
        ct_data = tissue_ct_means[tissue_ct_means["cell_type"] == ct].copy()
        if ct_data.empty:
            axes[i].text(0.5, 0.5, f"No data for {ct}", ha="center", va="center")
            continue
        
        ct_data["age_str"] = ct_data["age"].astype(str)
        ct_data["flight_str"] = ct_data["flight"].astype(str)
        ct_data["condition"] = ct_data["age_str"].str[:3] + "+" + ct_data["flight_str"]
        
        x = np.arange(len(conditions))
        width = 0.35
        for j, ds in enumerate(["Spleen", "BM"]):
            ds_data = ct_data[ct_data["dataset"] == ds]
            if ds_data.empty:
                continue
            means = []
            sems = []
            for cond in conditions:
                row = ds_data[ds_data["condition"] == cond]
                if not row.empty:
                    means.append(row["mean"].values[0])
                    sems.append(row["std"].values[0] / np.sqrt(row["count"].values[0]))
                else:
                    means.append(0)
                    sems.append(0)
            offset = (j - 0.5) * width
            axes[i].bar(x + offset, means, width, yerr=sems, label=ds, alpha=0.8, capsize=3)
        
        axes[i].set_xticks(x)
        axes[i].set_xticklabels(conditions)
        axes[i].set_title(f"{ct} - Interferon Module")
        axes[i].set_ylabel("Module Score")
        axes[i].tick_params(axis="x", rotation=45)
        axes[i].legend()
    
    plt.suptitle("Interferon Module Score by Tissue and Cell Type", fontsize=14)
    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "interferon_comparison.png"), dpi=150)
    plt.close()
    print("  Saved interferon_comparison.png", flush=True)
    
    # Simplified: B cell interferon only (spleen vs BM)
    b_data = tissue_ct_means[tissue_ct_means["cell_type"] == "B"].copy()
    if not b_data.empty:
        b_data["age_str"] = b_data["age"].astype(str)
        b_data["flight_str"] = b_data["flight"].astype(str)
        b_data["condition"] = b_data["age_str"].str[:3] + "+" + b_data["flight_str"]
        
        fig, ax = plt.subplots(figsize=(10, 6))
        
        x = np.arange(4)
        width = 0.35
        conditions = ["YNG+GC", "YNG+FLT", "OLD+GC", "OLD+FLT"]
        
        for i_ds, ds in enumerate(["Spleen", "BM"]):
            ds_data = b_data[b_data["dataset"] == ds]
            if ds_data.empty:
                continue
            means = []
            sems = []
            for cond in conditions:
                row = ds_data[ds_data["condition"] == cond]
                if not row.empty:
                    means.append(row["mean"].values[0])
                    sems.append((row["std"].values[0] / np.sqrt(row["count"].values[0])))
                else:
                    means.append(0)
                    sems.append(0)
            
            offset = (i_ds - 0.5) * width
            ax.bar(x + offset, means, width, yerr=sems, label=ds, alpha=0.8, capsize=3)
        
        ax.set_xticks(x)
        ax.set_xticklabels(conditions)
        ax.set_ylabel("Interferon Module Score")
        ax.set_title("B Cell Interferon Score: Spleen vs BM")
        ax.legend()
        
        plt.tight_layout()
        fig.savefig(os.path.join(OUTDIR, "bm_interferon_comparison.png"), dpi=150)
        plt.close()
        print("  Saved bm_interferon_comparison.png", flush=True)

# ============================================================
# Save joint with module scores
# ============================================================
print("\n--- Saving joint data with module scores ---", flush=True)
joint.write_h5ad(os.path.join(OUTDIR, "joint_adata.h5ad"))
print(f"  Updated joint_adata.h5ad", flush=True)

# Also save BM with module scores
bm.write_h5ad(os.path.join(OUTDIR, "bm_adata.h5ad"))
print(f"  Updated bm_adata.h5ad", flush=True)

# ============================================================
# Summary of key findings
# ============================================================
print("\n=== Module Score Summary ===", flush=True)
print(f"\nSignificant aging effects (p < 0.05) in BM:", flush=True)
for _, row in results_df[results_df["age_pval"] < 0.05].iterrows():
    print(f"  {row['tissue']:20} {row['cell_type']:20} {row['module']:15} "
          f"age_effect={row['age_effect_GC']:+.4f} p={row['age_pval']:.4f}", flush=True)

print(f"\nSignificant flight effects (p < 0.05) in BM:", flush=True)
for _, row in results_df[results_df["flight_pval_YNG"] < 0.05].iterrows():
    print(f"  {row['tissue']:20} {row['cell_type']:20} {row['module']:15} "
          f"flight_effect={row['flight_effect_YNG']:+.4f} p={row['flight_pval_YNG']:.4f}", flush=True)

print("\nDone with Step 6.", flush=True)
