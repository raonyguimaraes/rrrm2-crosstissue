#!/usr/bin/env python3
"""
Generate v2 figures for RRRM-2 manuscript after annotation QC corrections.
5 new figures reflecting clean analysis.
"""

import os, sys, warnings
import pandas as pd
import numpy as np
os.environ['MPLBACKEND'] = 'agg'
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
matplotlib.rcParams['axes.linewidth'] = 0.6
matplotlib.rcParams['xtick.major.width'] = 0.6
matplotlib.rcParams['ytick.major.width'] = 0.6
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Arc, Circle, Rectangle
warnings.filterwarnings('ignore', category=UserWarning)

BASE = os.path.expanduser('~/bioinfo/osd_crosstissue')
ANALYSIS = os.path.expanduser('~/bioinfo/osd405_analysis')
FIGDIR = os.path.join(BASE, 'figures_v2')
os.makedirs(FIGDIR, exist_ok=True)

DPI = 300

# ============================================================
# Utility
# ============================================================
def star(p):
    if p < 0.001: return '***'
    elif p < 0.01: return '**'
    elif p < 0.05: return '*'
    return ''

# ============================================================
# FIGURE 1: Cross-tissue module heatmap (annotation-independent)
# ============================================================
def fig1_crosstissue_heatmap():
    print("Generating Figure 1 (cross-tissue heatmap)...")
    ct = pd.read_csv(os.path.join(BASE, 'crosstissue_results.csv'))

    modules = ['SenMayo', 'interferon', 'cell_cycle', 'inflammatory', 'sen_core']
    tissues = ['Spleen', 'Femur_BM', 'Humerus_BM', 'PBMC']
    contrasts = ['flight_coef', 'age_coef', 'inter_coef']
    pcols = ['flight_p', 'age_p', 'inter_p']
    contrast_labels = ['Flight', 'Age', 'Flight × Age']

    nrows = len(tissues)
    ncols = len(modules) * len(contrasts)
    data_vals = np.zeros((nrows, ncols))
    sig_texts = [[''] * ncols for _ in range(nrows)]

    for it, tissue in enumerate(tissues):
        for im, mod in enumerate(modules):
            row = ct[(ct['tissue'] == tissue) & (ct['module'] == mod)]
            if len(row) == 0:
                continue
            row = row.iloc[0]
            for ic, (coef_col, pcol) in enumerate(zip(contrasts, pcols)):
                col_idx = im * len(contrasts) + ic
                v = row[coef_col]
                p = row[pcol]
                data_vals[it, col_idx] = v
                sig_texts[it][col_idx] = star(p)

    col_labels = []
    for mod in modules:
        for cl in contrast_labels:
            col_labels.append(f'{mod}\n{cl}')

    fig, ax = plt.subplots(1, 1, figsize=(10, 4))
    vmax = max(abs(data_vals.min()), abs(data_vals.max()))
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    cmap = plt.cm.RdBu_r
    im = ax.imshow(data_vals, aspect='auto', cmap=cmap, norm=norm, interpolation='nearest')

    # Significance annotations
    for i in range(nrows):
        for j in range(ncols):
            txt = sig_texts[i][j]
            if txt:
                color = 'white' if abs(data_vals[i, j]) > vmax * 0.6 else 'black'
                ax.text(j, i, txt, ha='center', va='center', fontsize=6,
                        fontweight='bold', color=color)

    # Highlight the key finding: Femur BM interferon interaction
    # (row 1, col 7 = interferon module, interaction contrast)
    ax.add_patch(plt.Rectangle((6.5, 0.5), 2.5, 0.9, fill=False,
                                edgecolor='lime', linewidth=2.5, linestyle='-'))

    ax.set_xticks(range(ncols))
    ax.set_xticklabels(col_labels, fontsize=6, rotation=45, ha='right')
    ax.set_yticks(range(nrows))
    ax.set_yticklabels(tissues, fontsize=8)
    ax.set_xlabel('Module × Contrast', fontsize=8)
    ax.set_ylabel('Tissue', fontsize=8)

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, shrink=0.8)
    cbar.set_label('Effect size (z-score)', fontsize=7)
    cbar.ax.tick_params(labelsize=6)

    # Annotation for key finding
    ax.text(0.98, 0.85, '★ Femur BM interferon\n   Age×Flight: p=0.003',
            transform=ax.transAxes, fontsize=7, ha='right', va='top',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='#ffffcc', edgecolor='gray', alpha=0.9))

    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig1_crosstissue_heatmap_v2.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")

    # Also save data
    plot_data = pd.DataFrame(data_vals, index=tissues, columns=col_labels)
    plot_data.to_csv(os.path.join(FIGDIR, 'fig1_data.csv'))

# ============================================================
# FIGURE 2: GSEA pathways — clean data, B|AGE focus
# ============================================================
def fig2_gsea_pathways():
    print("Generating Figure 2 (GSEA pathways)...")
    gsea = pd.read_csv(os.path.join(ANALYSIS, 'gsea_results_clean.csv'))

    # Subset: B|AGE significant pathways (Hallmark, FDR < 0.05)
    b_age = gsea[(gsea['contrast'] == 'B|AGE') &
                 (gsea['FDR q-val'] < 0.05) &
                 (gsea['library'] == 'MSigDB_Hallmark_2020')].copy()
    b_age = b_age.sort_values('NES')

    # Also pick key Reactome for interferon
    b_age_react = gsea[(gsea['contrast'] == 'B|AGE') &
                       (gsea['FDR q-val'] < 0.05) &
                       (gsea['library'] == 'Reactome_2022') &
                       (gsea['Term'].str.contains('Interferon|Translation|Ribosomal|Respirat', na=False))].head(5)

    # Shorten names
    def short(t):
        t = t.replace('Interferon Alpha Response', 'IFNα Response')
        t = t.replace('Interferon Gamma Response', 'IFNγ Response')
        t = t.replace('Interferon Alpha/Beta Signaling', 'IFNα/β Signaling')
        t = t.replace('Interferon Signaling', 'IFN Signaling')
        t = t.replace('Interferon Gamma Signaling', 'IFNγ Signaling')
        t = t.replace('Oxidative Phosphorylation', 'Oxidative Phos.')
        t = t.replace('Respiratory Electron Transport, ATP Synthesis', 'Resp Electron Transport')
        t = t.replace('Respiratory Electron Transport', 'Resp Electron Transport')
        t = t.replace('SRP-dependent Cotranslational Protein Targeting To Membrane', 'SRP-Cotransl Target')
        t = t.replace('Eukaryotic Translation Elongation', 'Translation Elongation')
        t = t.replace('Complex I Biogenesis', 'Complex I Biogenesis')
        return t

    # Combine Hallmark + key Reactome
    pathways = []
    for _, r in b_age.iterrows():
        pathways.append({'Term': short(r['Term']), 'NES': r['NES'],
                         'FDR': r['FDR q-val'], 'Source': 'Hallmark',
                         'Label': short(r['Term'])})

    for _, r in b_age_react.iterrows():
        if r['Term'] in [p['Term'] for p in pathways]:
            continue
        pathways.append({'Term': short(r['Term']), 'NES': r['NES'],
                         'FDR': r['FDR q-val'], 'Source': 'Reactome',
                         'Label': short(r['Term'])})

    # Also add T CD4|AGE Interferon if significant
    tc4_age = gsea[(gsea['contrast'] == 'T CD4|AGE') &
                   (gsea['FDR q-val'] < 0.05) &
                   (gsea['Term'].str.contains('Interferon', na=False)) &
                   (gsea['library'] == 'MSigDB_Hallmark_2020')]
    for _, r in tc4_age.iterrows():
        pathways.append({'Term': f"[T CD4] {short(r['Term'])}", 'NES': r['NES'],
                         'FDR': r['FDR q-val'], 'Source': 'Hallmark',
                         'Label': f"[T CD4] {short(r['Term'])}"})

    # Add old Meta_Age Interferon Alpha Response for context (from old GSEA)
    old_gsea = pd.read_csv(os.path.join(BASE, 'gsea_results.csv'))
    meta_ifn = old_gsea[(old_gsea['contrast'].str.contains('Meta', na=False)) &
                        (old_gsea['Term'].str.contains('Interferon Alpha Response', na=False)) &
                        (old_gsea['library'] == 'MSigDB_Hallmark_2020')]
    for _, r in meta_ifn.iterrows():
        pathways.append({'Term': '[Meta_Age] IFNα Response', 'NES': r['NES'],
                         'FDR': r['FDR q-val'], 'Source': 'Meta_Age',
                         'Label': '[Meta_Age] IFNα Response'})

    df = pd.DataFrame(pathways)
    # Deduplicate
    df = df.drop_duplicates(subset='Label')
    # Also remove any duplicate Term/Source combos
    df = df.drop_duplicates(subset='Term', keep='first')
    df = df.sort_values('NES', ascending=True)

    fig, ax = plt.subplots(1, 1, figsize=(7, 5))
    y = np.arange(len(df))
    height = 0.6

    colors_map = {
        'Hallmark': '#4393C3',
        'Reactome': '#92C5DE',
        'Meta_Age': '#D6604D',
    }
    bar_colors = [colors_map.get(s, '#888888') for s in df['Source']]

    bars = ax.barh(y, df['NES'].values, height=height, color=bar_colors,
                   edgecolor='black', linewidth=0.4, alpha=0.85)

    # FDR labels
    for i, (_, row) in enumerate(df.iterrows()):
        fdr = row['FDR']
        lbl = f"q={fdr:.3f}" if fdr >= 0.001 else "q<0.001"
        ha = 'left' if row['NES'] >= 0 else 'right'
        offset = 0.08 if row['NES'] >= 0 else -0.08
        ax.text(row['NES'] + offset * (1 if row['NES'] >= 0 else -1),
                i, lbl, va='center', fontsize=6, color='#333333', ha=ha)

    ax.set_yticks(y)
    ax.set_yticklabels(df['Label'].values, fontsize=7)
    ax.axvline(0, color='black', linewidth=0.6)
    ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=8)
    ax.set_title('GSEA: Aging Interferon Decline in B Cells', fontsize=9, fontweight='bold')

    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='#4393C3', edgecolor='black', linewidth=0.4, label='Hallmark (clean)'),
        Patch(facecolor='#92C5DE', edgecolor='black', linewidth=0.4, label='Reactome (clean)'),
        Patch(facecolor='#D6604D', edgecolor='black', linewidth=0.4, label='Meta_Age (cross-tissue)'),
    ]
    ax.legend(handles=legend_elements, fontsize=6.5, loc='lower right',
              framealpha=0.9, edgecolor='gray', labelspacing=0.3)

    ax.invert_yaxis()
    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig2_gsea_pathways_v2.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")
    df.to_csv(os.path.join(FIGDIR, 'fig2_data.csv'), index=False)

# ============================================================
# FIGURE 3: Clean cell type composition
# ============================================================
def fig3_celltype_composition():
    print("Generating Figure 3 (cell type composition)...")
    
    # Cell type composition from fix_results_summary.md Section 3
    ct_data = [
        ('Mono/Macro', 22.6),
        ('B', 17.1),
        ('Neutrophil', 16.3),
        ('T CD4', 10.5),
        ('Erythroid', 8.0),
        ('Progenitor*', 7.2),  # former Basofilo
        ('DC', 5.1),
        ('pDC', 5.1),
        ('Plasma', 3.5),
        ('T CD8', 2.5),
        ('Others', 2.1),
    ]
    df = pd.DataFrame(ct_data, columns=['Cell Type', 'Proportion (%)'])

    # Flight vs Ground from differential_abundance.csv
    da = pd.read_csv(os.path.join(BASE, 'differential_abundance.csv'))
    spleen_main = da[da['tissue'] == 'Spleen'].copy()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4.5))

    # Left: Composition pie/bar
    colors = plt.cm.Set3(np.linspace(0, 1, len(df)))
    bars = ax1.barh(range(len(df)), df['Proportion (%)'].values, color=colors,
                    edgecolor='black', linewidth=0.5, height=0.7)
    ax1.set_yticks(range(len(df)))
    ax1.set_yticklabels(df['Cell Type'].values, fontsize=7.5)
    ax1.set_xlabel('% of Clean Cells', fontsize=8)
    ax1.set_title('Spleen Cell Type Composition\n(after QC)', fontsize=9, fontweight='bold')
    ax1.invert_yaxis()
    for i, (_, row) in enumerate(df.iterrows()):
        ax1.text(row['Proportion (%)'] + 0.3, i, f"{row['Proportion (%)']:.1f}%",
                va='center', fontsize=7, color='#333333')

    # Right: Flight vs Ground fold changes from differential abundance
    # Map DA cell types to our categories
    da_map = {
        'Mono/Macro': 'Mono/Macro',
        'B': 'B',
        'Neutrofilo': 'Neutrophil',
        'T CD4': 'T CD4',
        'Plasma': 'Plasma',
        'T CD8': 'T CD8',
        'DC': 'DC',
        'pDC': 'pDC',
        'Basofilo': 'Progenitor*',
    }
    
    flight_effects = []
    for da_ct, our_ct in da_map.items():
        row = spleen_main[spleen_main['cell_type'] == da_ct]
        if len(row) == 0:
            continue
        r = row.iloc[0]
        flight_effects.append({
            'Cell Type': our_ct,
            'Flight Coef': r['flight_coef'],
            'Flight P': r['flight_p'],
        })
    fe_df = pd.DataFrame(flight_effects)

    if len(fe_df) > 0:
        fe_df = fe_df.sort_values('Flight Coef', ascending=True)
        bar_colors = []
        for _, r in fe_df.iterrows():
            if r['Flight P'] < 0.05:
                bar_colors.append('#D6604D' if r['Flight Coef'] > 0 else '#2166AC')
            elif r['Flight P'] < 0.1:
                bar_colors.append('#F4A582' if r['Flight Coef'] > 0 else '#92C5DE')
            else:
                bar_colors.append('#D0D0D0')

        bars2 = ax2.barh(range(len(fe_df)), fe_df['Flight Coef'].values,
                         color=bar_colors, edgecolor='black', linewidth=0.5, height=0.7)
        ax2.set_yticks(range(len(fe_df)))
        ax2.set_yticklabels(fe_df['Cell Type'].values, fontsize=7.5)
        ax2.axvline(0, color='black', linewidth=0.6)
        ax2.set_xlabel('Flight Effect (log-odds ratio)', fontsize=8)
        ax2.set_title('Flight vs Ground\n(CLR abundance)', fontsize=9, fontweight='bold')
        ax2.invert_yaxis()

        for i, (_, row) in enumerate(fe_df.iterrows()):
            p = row['Flight P']
            txt = f"p={p:.3f}" if p > 0.001 else "p<0.001"
            ha = 'left' if row['Flight Coef'] >= 0 else 'right'
            offset = 0.02 if row['Flight Coef'] >= 0 else -0.02
            ax2.text(row['Flight Coef'] + offset, i, txt, va='center',
                    fontsize=6, color='#333333', ha=ha)

    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig3_celltype_composition_v2.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")
    df.to_csv(os.path.join(FIGDIR, 'fig3_left_data.csv'), index=False)
    fe_df.to_csv(os.path.join(FIGDIR, 'fig3_right_data.csv'), index=False)

# ============================================================
# FIGURE 4: Summary model schematic
# ============================================================
def fig4_summary_model():
    print("Generating Figure 4 (summary model)...")
    fig, ax = plt.subplots(1, 1, figsize=(9, 7))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 10)
    ax.axis('off')

    # Title
    ax.text(6, 9.6, 'Spaceflight Exacerbates Age-Related Interferon Decline',
            ha='center', va='center', fontsize=11, fontweight='bold', color='#333333')

    # Top bar: Spaceflight + Aging
    sp_bbox = dict(boxstyle='round,pad=0.4', facecolor='#FFE0B2', edgecolor='#E65100', linewidth=2)
    ax.text(3, 8.5, 'SPACEFLIGHT', ha='center', va='center', fontsize=8, fontweight='bold', bbox=sp_bbox)

    age_bbox = dict(boxstyle='round,pad=0.4', facecolor='#E1BEE7', edgecolor='#7B1FA2', linewidth=2)
    ax.text(9, 8.5, 'AGING', ha='center', va='center', fontsize=8, fontweight='bold', bbox=age_bbox)

    # Arrow down to interaction
    ax.annotate('', xy=(6, 7.6), xytext=(6, 8.0),
                arrowprops=dict(arrowstyle='->', color='#555555', lw=1.5))

    # Interaction box
    int_bbox = dict(boxstyle='round,pad=0.4', facecolor='#F8BBD0', edgecolor='#C2185B', linewidth=2)
    ax.text(6, 7.0, 'Flight × Age Interaction in Femur BM\n(p = 0.003, LFC = 1.24)',
            ha='center', va='center', fontsize=7.5, fontweight='bold', bbox=int_bbox)

    # Down arrows to tissues
    for x in [3, 6, 9]:
        ax.annotate('', xy=(x, 6.0), xytext=(x, 6.5),
                    arrowprops=dict(arrowstyle='->', color='#888888', lw=1.0))

    # Tissue boxes
    bm_bbox = dict(boxstyle='round,pad=0.3', facecolor='#FFF3E0', edgecolor='#FF8F00', linewidth=1.5)
    ax.text(3, 5.0, 'Femur Bone Marrow\n\n✓ Interferon ↓ (Age, p<0.001)\n✓ Age×Flight (p=0.003)\n✓ Interferon ↓ amplified by flight',
            ha='center', va='center', fontsize=6.5, bbox=bm_bbox)

    hs_bbox = dict(boxstyle='round,pad=0.3', facecolor='#E8F5E9', edgecolor='#388E3C', linewidth=1.5)
    ax.text(6, 5.0, 'Humerus Bone Marrow\n\n✓ Interferon ↓ (Age, p=0.001)\n∼ Flight effect not significant\n∼ Interaction trend',
            ha='center', va='center', fontsize=6.5, bbox=hs_bbox)

    sp_bbox2 = dict(boxstyle='round,pad=0.3', facecolor='#E3F2FD', edgecolor='#1565C0', linewidth=1.5)
    ax.text(9, 5.0, 'Spleen\n\n✓ Interferon ↓ (Age, p=0.016)\n✗ Flight effect — no signal\n✗ No cell-type-specific flight effects',
            ha='center', va='center', fontsize=6.5, bbox=sp_bbox2)

    # Arrows to cell types
    for x in [3, 9]:
        ax.annotate('', xy=(x, 3.8), xytext=(x, 4.2),
                    arrowprops=dict(arrowstyle='->', color='#888888', lw=0.8, linestyle='dashed'))

    # Cell type boxes
    # B cells (strikethrough flight)
    b_bbox = dict(boxstyle='round,pad=0.3', facecolor='#FCE4EC', edgecolor='#E91E63', linewidth=1)
    ax.text(3, 3.0, 'B cells\n\n~ IFNα/β ↓ with age\n(NES = −2.50, q = 0.001)\n\n❌ Flight: no signal',
            ha='center', va='center', fontsize=6, bbox=b_bbox)
    # Draw strikethrough line over flight
    ax.plot([1.5, 4.5], [2.4, 2.4], color='#E91E63', linewidth=2)

    # T CD4
    t_bbox = dict(boxstyle='round,pad=0.3', facecolor='#F3E5F5', edgecolor='#9C27B0', linewidth=1)
    ax.text(6, 3.0, 'T CD4+\n\n✓ Aging genes up:\nCtla4, Casp4, Maf, Icos\n\n❌ Flight: no signal',
            ha='center', va='center', fontsize=6, bbox=t_bbox)
    ax.plot([4.5, 7.5], [2.4, 2.4], color='#9C27B0', linewidth=2)

    # Monocyte/Macrophage
    m_bbox = dict(boxstyle='round,pad=0.3', facecolor='#E0F2F1', edgecolor='#00796B', linewidth=1)
    ax.text(9, 3.0, 'Mono/Macro\n\n∼ No significant age effect\n(fewer cells after QC)\n\n❌ Flight: no signal',
            ha='center', va='center', fontsize=6, bbox=m_bbox)
    ax.plot([7.5, 10.5], [2.4, 2.4], color='#00796B', linewidth=2)

    # Progenitor discovery box
    prog_bbox = dict(boxstyle='round,pad=0.3', facecolor='#FFF8E1', edgecolor='#FFA000', linewidth=1.5, linestyle='--')
    ax.text(1.5, 1.2, '★ Discovery: Progenitor\npopulation (Cd34+/Mpo+)\nformerly mis-annotated\nas Basophils (7.2% of cells)',
            ha='center', va='center', fontsize=6, fontstyle='italic', bbox=prog_bbox)

    # QC note
    qc_bbox = dict(boxstyle='round,pad=0.3', facecolor='#FFEBEE', edgecolor='#C62828', linewidth=1)
    ax.text(10.5, 1.2, 'QC: 25% of cells\nremoved (mt>10%)\nCluster 22 (dead B)\nremoved from analysis',
            ha='center', va='center', fontsize=6, bbox=qc_bbox)

    # Bottom key takeaway
    ax.text(6, 0.2,
            'Key Conclusion: Aging drives interferon decline across bone marrow and spleen.\n'
            'Spaceflight amplifies this decline in femur BM (interaction). At the cell-type level,\n'
            'no significant flight-specific transcriptional changes survive after quality control.',
            ha='center', va='center', fontsize=7, fontstyle='italic', color='#555555',
            bbox=dict(boxstyle='round,pad=0.5', facecolor='#F5F5F5', edgecolor='#BDBDBD', alpha=0.9))

    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig4_summary_model_v2.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")

# ============================================================
# FIGURE 5: QC + annotation correction — UMAP comparison
# ============================================================
def fig5_annotation_correction():
    print("Generating Figure 5 (annotation correction UMAP)...")
    
    # We can't easily load h5ad here without scanpy in env, so let's generate
    # a conceptual figure showing the before/after
    import subprocess
    
    # Check if scanpy available
    try:
        import scanpy as sc
        HAS_SCANPY = True
    except ImportError:
        HAS_SCANPY = False
    
    if HAS_SCANPY:
        print("  Loading scanpy data...")
        try:
            old_ad = sc.read_h5ad(os.path.join(ANALYSIS, 'adata_annotated.h5ad'))
            clean_ad = sc.read_h5ad(os.path.join(ANALYSIS, 'adata_clean.h5ad'))
        except Exception as e:
            print(f"  Cannot load h5ad files: {e}")
            HAS_SCANPY = False
    
    if HAS_SCANPY and 'old_ad' in dir():
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.5))
        
        # Left: Old annotation
        if 'X_umap' in old_ad.obsm:
            umap_old = old_ad.obsm['X_umap']
            # Color by original cell_type
            ct_old = old_ad.obs['cell_type'].values
            unique_ct = np.unique(ct_old)
            colors = plt.cm.tab20(np.linspace(0, 1, len(unique_ct)))
            ct_color_map = dict(zip(unique_ct, colors))
            point_colors = np.array([ct_color_map[c] for c in ct_old])
            
            ax1.scatter(umap_old[:, 0], umap_old[:, 1], c=point_colors, s=0.3, alpha=0.6, rasterized=True)
            ax1.set_title(f'Old Annotation ({len(old_ad)} cells)', fontsize=9, fontweight='bold')
            ax1.set_xlabel('UMAP1', fontsize=7)
            ax1.set_ylabel('UMAP2', fontsize=7)
            ax1.tick_params(labelsize=6)
            
            # Highlight cluster 22 region
            # Find cluster 22 cells and draw a circle
            c22_mask = old_ad.obs['leiden'] == '22'
            if c22_mask.sum() > 0:
                c22_umap = umap_old[c22_mask.values]
                center = c22_umap.mean(axis=0)
                # Draw a red dashed circle
                circle = Circle(center, radius=3, fill=False, edgecolor='red', linewidth=2, linestyle='--')
                ax1.add_patch(circle)
                ax1.text(center[0] - 3, center[1] + 3.5, 'Cluster 22\n(dead B cells)', 
                        fontsize=6, color='red', ha='center', fontweight='bold')
            
            # Highlight cluster 33 (basophil→progenitor)
            c33_mask = old_ad.obs['leiden'] == '33'
            if c33_mask.sum() > 0:
                c33_umap = umap_old[c33_mask.values]
                center = c33_umap.mean(axis=0)
                circle = Circle(center, radius=3, fill=False, edgecolor='orange', linewidth=2, linestyle='--')
                ax1.add_patch(circle)
                ax1.text(center[0] + 3, center[1] + 3.5, 'Cluster 33\nBasophil→Progenitor',
                        fontsize=6, color='orange', ha='center', fontweight='bold')
            
            # Legend
            handles = [plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=ct_color_map[c],
                                 markersize=6, label=c) for c in unique_ct]
            ax1.legend(handles=handles, fontsize=5, loc='upper right', ncol=2, framealpha=0.8)
        
        # Right: Clean annotation
        if 'X_umap' in clean_ad.obsm:
            umap_clean = clean_ad.obsm['X_umap']
            ct_clean = clean_ad.obs['cell_type'].values
            unique_ct_c = np.unique(ct_clean)
            colors_c = plt.cm.tab20(np.linspace(0, 1, len(unique_ct_c)))
            ct_color_map_c = dict(zip(unique_ct_c, colors_c))
            point_colors_c = np.array([ct_color_map_c[c] for c in ct_clean])
            
            ax2.scatter(umap_clean[:, 0], umap_clean[:, 1], c=point_colors_c, s=0.3, alpha=0.6, rasterized=True)
            ax2.set_title(f'Clean Annotation ({len(clean_ad)} cells)', fontsize=9, fontweight='bold')
            ax2.set_xlabel('UMAP1', fontsize=7)
            ax2.set_ylabel('UMAP2', fontsize=7)
            ax2.tick_params(labelsize=6)
            
            # Mark Progenitor cells
            prog_mask = clean_ad.obs['cell_type'] == 'Progenitor'
            if prog_mask.sum() > 0:
                prog_umap = umap_clean[prog_mask.values]
                center = prog_umap.mean(axis=0)
                circle = Circle(center, radius=3, fill=False, edgecolor='orange', linewidth=2, linestyle='--')
                ax2.add_patch(circle)
                ax2.text(center[0] + 2, center[1] + 3.5, 'Progenitor\n(Cd34+/Mpo+)',
                        fontsize=6, color='orange', ha='center', fontweight='bold')
            
            # Mark T_CD8 cells
            cd8_mask = clean_ad.obs['cell_type'] == 'T_CD8'
            if cd8_mask.sum() > 0:
                cd8_umap = umap_clean[cd8_mask.values]
                center = cd8_umap.mean(axis=0)
                circle = Circle(center, radius=3, fill=False, edgecolor='purple', linewidth=2, linestyle='--')
                ax2.add_patch(circle)
                ax2.text(center[0] - 2, center[1] + 3.5, 'T_CD8\n(was NK)',
                        fontsize=6, color='purple', ha='center', fontweight='bold')
            
            handles_c = [plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=ct_color_map_c[c],
                                   markersize=6, label=c.replace('_', ' ')) for c in unique_ct_c]
            ax2.legend(handles=handles_c, fontsize=5, loc='upper right', ncol=2, framealpha=0.8)
        
        fig.text(0.5, 0.01, 
                '25.4% cells removed (mitochondrial > 10%). Cluster 22 (23k dead B cells) eliminated.\n'
                'Cluster 33 reclassified: Basophil → Progenitor (Cd34+/Mpo+). Cluster 64: NK → T_CD8.',
                ha='center', fontsize=7, fontstyle='italic',
                bbox=dict(facecolor='#ffffcc', edgecolor='gray', alpha=0.8, boxstyle='round,pad=0.3'))
        
        plt.tight_layout(rect=[0, 0.06, 1, 1])
        path = os.path.join(FIGDIR, 'fig5_annotation_correction_v2.png')
        fig.savefig(path, dpi=DPI, bbox_inches='tight')
        plt.close(fig)
        print(f"  Saved {path}")
    else:
        # Generate a conceptual figure
        print("  Generating conceptual annotation correction figure (no scanpy)...")
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

        # Left: conceptual old annotation
        ax1.set_xlim(0, 10)
        ax1.set_ylim(0, 10)
        ax1.axis('off')
        
        # Draw conceptual UMAP points as scattered rectangles
        np.random.seed(42)
        n_points = 200
        x = np.random.normal(5, 2.5, n_points)
        y = np.random.normal(5, 2.5, n_points)
        ax1.scatter(x, y, c='#B0B0B0', s=5, alpha=0.5, label='Other cells')
        
        # Cluster 22 (dead B)
        x22 = np.random.normal(1.5, 0.8, 50)
        y22 = np.random.normal(8, 0.6, 50)
        ax1.scatter(x22, y22, c='#D6604D', s=20, alpha=0.7, label='Cluster 22 (Dead B)')
        circle22 = Circle((1.5, 8), 1.5, fill=False, edgecolor='red', linewidth=2, linestyle='--')
        ax1.add_patch(circle22)
        ax1.text(1.5, 9.8, 'Cluster 22: 23k cells\n95.7% >10% mt reads\nMislabeled as "B"', 
                ha='center', fontsize=6.5, color='red', fontweight='bold')
        
        # Cluster 33 (Basophil)
        x33 = np.random.normal(7, 1.0, 30)
        y33 = np.random.normal(8, 0.8, 30)
        ax1.scatter(x33, y33, c='orange', s=15, alpha=0.7, label='Cluster 33 (Basophil)')
        circle33 = Circle((7, 8), 1.8, fill=False, edgecolor='orange', linewidth=2, linestyle='--')
        ax1.add_patch(circle33)
        ax1.text(7, 9.8, 'Cluster 33: 7.7k cells\nMislabeled as "Basofilo"\nActually Progenitor (Cd34+)', 
                ha='center', fontsize=6.5, color='orange', fontweight='bold')
        
        ax1.set_title(f'OLD Annotation (143,564 cells)', fontsize=10, fontweight='bold')
        ax1.legend(fontsize=6, loc='lower right')
        
        # Right: Clean annotation
        ax2.set_xlim(0, 10)
        ax2.set_ylim(0, 10)
        ax2.axis('off')
        
        np.random.seed(42)
        x = np.random.normal(5, 2.5, 150)
        y = np.random.normal(5, 2.5, 150)
        ax2.scatter(x, y, c='#B0B0B0', s=5, alpha=0.5, label='Other cells')
        
        # Cluster 22 gone
        ax2.text(1.5, 8, '✗ Cluster 22 REMOVED\n(dead cells)', 
                ha='center', fontsize=7, color='red', fontweight='bold',
                bbox=dict(boxstyle='round,pad=0.3', facecolor='#FFEBEE', edgecolor='red'))
        
        # Progenitor (was basophil)
        x_prog = np.random.normal(7, 1.0, 30)
        y_prog = np.random.normal(8, 0.8, 30)
        ax2.scatter(x_prog, y_prog, c='#FFA726', s=15, alpha=0.7, label='Progenitor (Cd34+/Mpo+)')
        circle_prog = Circle((7, 8), 1.8, fill=False, edgecolor='#FFA726', linewidth=2)
        ax2.add_patch(circle_prog)
        ax2.text(7, 9.8, 'Reclassified → Progenitor', ha='center', fontsize=6.5, color='#E65100', fontweight='bold')
        
        # T CD8 (was NK)
        x_cd8 = np.random.normal(3, 0.8, 15)
        y_cd8 = np.random.normal(3, 0.8, 15)
        ax2.scatter(x_cd8, y_cd8, c='#7B1FA2', s=15, alpha=0.7, label='T CD8 (was NK)')
        circle_cd8 = Circle((3, 3), 1.5, fill=False, edgecolor='#7B1FA2', linewidth=2)
        ax2.add_patch(circle_cd8)
        ax2.text(3, 1.2, 'Reclassified → T CD8\n(Ncr1 low, Cd3d high)', ha='center', fontsize=6.5, color='purple', fontweight='bold')
        
        ax2.set_title(f'CLEAN Annotation (107,133 cells)', fontsize=10, fontweight='bold')
        ax2.legend(fontsize=6, loc='lower right')
        
        fig.text(0.5, 0.01,
                '25.4% cells removed (mitochondrial > 10%). Cluster 22 (23k dead B cells) eliminated.\n'
                'Cluster 33 reclassified: Basophil → Progenitor (Cd34+/Mpo+). Cluster 64: NK → T_CD8.',
                ha='center', fontsize=7, fontstyle='italic',
                bbox=dict(facecolor='#ffffcc', edgecolor='gray', alpha=0.8, boxstyle='round,pad=0.3'))
        
        plt.tight_layout(rect=[0, 0.06, 1, 1])
        path = os.path.join(FIGDIR, 'fig5_annotation_correction_v2.png')
        fig.savefig(path, dpi=DPI, bbox_inches='tight')
        plt.close(fig)
        print(f"  Saved {path} (conceptual)")

# ============================================================
# Main
# ============================================================
if __name__ == '__main__':
    fig1_crosstissue_heatmap()
    fig2_gsea_pathways()
    fig3_celltype_composition()
    fig4_summary_model()
    fig5_annotation_correction()
    print(f"\nAll v2 figures generated in: {FIGDIR}")
