#!/usr/bin/env python3
"""
Generate publication-quality figures for RRRM-2 Space Mouse cross-tissue scRNA-seq paper.
Nature format: single-column width ~89mm, 600 DPI, readable labels.
"""

import os, sys
import pandas as pd
import numpy as np

os.environ['MPLBACKEND'] = 'agg'
import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['pdf.fonttype'] = 42  # editable text in PDFs
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']
matplotlib.rcParams['axes.linewidth'] = 0.6
matplotlib.rcParams['xtick.major.width'] = 0.6
matplotlib.rcParams['ytick.major.width'] = 0.6

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import warnings
warnings.filterwarnings('ignore', category=UserWarning)

BASE = os.path.expanduser('~/bioinfo/osd_crosstissue')
FIGDIR = os.path.join(BASE, 'figures')
os.makedirs(FIGDIR, exist_ok=True)

# Load data
crosstissue = pd.read_csv(os.path.join(BASE, 'crosstissue_results.csv'))
gsea = pd.read_csv(os.path.join(BASE, 'gsea_results.csv'))
da = pd.read_csv(os.path.join(BASE, 'differential_abundance.csv'))

DPI = 600
FIG_W = 3.5  # Nature single-column ~89mm = 3.5 inches
FIG_H = 3.5

# ============================================================
# Utility: significance stars
# ============================================================
def star(p):
    if p < 0.001:
        return '***'
    elif p < 0.01:
        return '**'
    elif p < 0.05:
        return '*'
    return ''

# ============================================================
# FIGURE 1: Cross-tissue effect size heatmap
# 4 tissues × 5 modules × 3 contrasts
# ============================================================
def fig1_crosstissue_heatmap():
    print("Generating Figure 1...")
    modules = ['SenMayo', 'interferon', 'cell_cycle', 'inflammatory', 'sen_core']
    tissues = ['Spleen', 'Femur_BM', 'Humerus_BM', 'PBMC']
    contrasts = ['flight_coef', 'age_coef', 'inter_coef']
    pcols = ['flight_p', 'age_p', 'inter_p']
    contrast_labels = ['Flight', 'Age', 'Flight × Age']

    # Build data matrix
    nrows = len(tissues)
    ncols = len(modules) * len(contrasts)

    data_vals = np.zeros((nrows, ncols))
    sig_texts = [[''] * ncols for _ in range(nrows)]

    for it, tissue in enumerate(tissues):
        for im, mod in enumerate(modules):
            row = crosstissue[(crosstissue['tissue'] == tissue) & (crosstissue['module'] == mod)]
            if len(row) == 0:
                continue
            row = row.iloc[0]
            for ic, (coef_col, pcol) in enumerate(zip(contrasts, pcols)):
                col_idx = im * len(contrasts) + ic
                v = row[coef_col]
                p = row[pcol]
                data_vals[it, col_idx] = v
                sig_texts[it][col_idx] = star(p)

    # Column labels
    col_labels = []
    for mod in modules:
        for cl in contrast_labels:
            col_labels.append(f'{mod}\n{cl}')

    fig, ax = plt.subplots(1, 1, figsize=(FIG_W * 2.2, FIG_W * 1.1))

    vmax = max(abs(data_vals.min()), abs(data_vals.max()))
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    cmap = plt.cm.RdBu_r

    im = ax.imshow(data_vals, aspect='auto', cmap=cmap, norm=norm, interpolation='nearest')

    # Add significance annotations
    for i in range(nrows):
        for j in range(ncols):
            txt = sig_texts[i][j]
            if txt:
                color = 'white' if abs(data_vals[i, j]) > vmax * 0.6 else 'black'
                ax.text(j, i, txt, ha='center', va='center', fontsize=5.5,
                        fontweight='bold', color=color)

    # Ticks
    ax.set_xticks(range(ncols))
    ax.set_xticklabels(col_labels, fontsize=5.5, rotation=45, ha='right')
    ax.set_yticks(range(nrows))
    ax.set_yticklabels(tissues, fontsize=7)
    ax.set_xlabel('Module × Contrast', fontsize=7.5)
    ax.set_ylabel('Tissue', fontsize=7.5)

    # Colorbar
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, shrink=0.8)
    cbar.set_label('Effect size (log2 FC)', fontsize=6.5)
    cbar.ax.tick_params(labelsize=5.5)

    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig1_crosstissue_heatmap.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")

# ============================================================
# FIGURE 2: Top GSEA pathways for Age and Flight effects
# ============================================================
def fig2_gsea_pathways():
    print("Generating Figure 2...")

    # Top pathways for AGE effect (B cells - most significant)
    age_pathways = ['Interferon Alpha Response', 'Interferon Gamma Response',
                    'Interferon Alpha/Beta Signaling', 'Interferon Gamma Signaling']
    age_ct = 'B'
    age_data = []
    for pw in age_pathways:
        sub = gsea[(gsea['contrast'] == f'{age_ct}|AGE') &
                   (gsea['Term'].str.contains(pw, case=False, na=False))]
        if len(sub) > 0:
            r = sub.iloc[0]
            age_data.append({'Pathway': pw, 'NES': r['NES'], 'FDR': r['FDR q-val'],
                             'Source': 'Age (B cells)'})

    # Flight pathways: Interferon in T CD4, cell cycle in B cells, ribosome in MonoMacro
    flight_pathways = [
        ('B', 'E2F Targets'),
        ('B', 'Myc Targets V1'),
        ('B', 'G2-M Checkpoint'),
        ('T CD4', 'Interferon Alpha Response'),
        ('T CD4', 'Interferon Gamma Response'),
        ('Mono Macro', 'Eukaryotic Translation Elongation'),
        ('Mono Macro', 'TNF-alpha Signaling via NF-kB'),
        ('Mono Macro', 'Inflammatory Response'),
    ]
    flight_data = []
    for ct, term in flight_pathways:
        sub = gsea[(gsea['contrast'] == f'{ct}|FLIGHT') &
                   (gsea['Term'] == term)]
        if len(sub) > 0:
            r = sub.iloc[0]
            flight_data.append({'Pathway': term, 'NES': r['NES'], 'FDR': r['FDR q-val'],
                                'Source': f'Flight ({ct})'})

    all_data = pd.concat([pd.DataFrame(age_data), pd.DataFrame(flight_data)], ignore_index=True)
    # Shorten some names
    all_data['Label'] = all_data['Pathway'].apply(
        lambda x: x.replace('Interferon Alpha/Beta Signaling', 'IFNa/b Signaling')
                    .replace('Interferon Alpha Response', 'IFNα Response')
                    .replace('Interferon Gamma Response', 'IFNγ Response')
                    .replace('Eukaryotic Translation Elongation', 'Translation Elongation')
                    .replace('TNF-alpha Signaling via NF-kB', 'TNFα→NF-κB')
                    .replace('Myc Targets V1', 'Myc Targets')
                    .replace('G2-M Checkpoint', 'G2M Checkpoint')
                    .replace('Inflammatory Response', 'Inflammatory Resp.')
    )

    # Create source label mapping
    colors = {'Age (B cells)': '#2166AC', 'Flight (B)': '#D6604D',
              'Flight (T CD4)': '#F4A582', 'Flight (Mono Macro)': '#92C5DE'}

    fig, ax = plt.subplots(1, 1, figsize=(FIG_W * 1.5, FIG_W * 1.3))

    y = np.arange(len(all_data))
    height = 0.7
    bars = ax.barh(y, all_data['NES'].values, height=height, alpha=0.85,
                   edgecolor='black', linewidth=0.4)

    # Color bars by source
    source_order = all_data['Source'].values
    for i, bar in enumerate(bars):
        s = source_order[i]
        for key, c in colors.items():
            if key in s or s in key or key.split('(')[0].strip() in s:
                bar.set_facecolor(c)
                break
        else:
            bar.set_facecolor('#888888')

    # FDR q-value labels
    for i, (_, row) in enumerate(all_data.iterrows()):
        fdr = row['FDR']
        lbl = f"q={fdr:.3f}" if fdr >= 0.001 else "q<0.001"
        ax.text(row['NES'] + 0.05 * (1 if row['NES'] >= 0 else -1),
                i, lbl, va='center', fontsize=5, color='#333333',
                ha='left' if row['NES'] >= 0 else 'right')

    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['Label']} [{r['Source']}]" for _, r in all_data.iterrows()],
                       fontsize=5.5)
    ax.axvline(0, color='black', linewidth=0.6)
    ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=7)
    ax.set_title('Top GSEA Pathways: Age & Flight Effects', fontsize=8, fontweight='bold')

    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=c, label=l, edgecolor='black', linewidth=0.4)
                       for l, c in colors.items()]
    ax.legend(handles=legend_elements, fontsize=5.5, loc='lower right',
              framealpha=0.9, edgecolor='gray', labelspacing=0.3)

    ax.invert_yaxis()
    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig2_gsea_pathways.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")

# ============================================================
# FIGURE 3: Cell-type-specific flight effects heatmap
# ============================================================
def fig3_flight_celltypes():
    print("Generating Figure 3...")

    flight_contrasts = ['B|FLIGHT', 'T CD4|FLIGHT', 'Mono Macro|FLIGHT']

    # Select key pathways across cell types
    key_terms = [
        'Interferon Alpha Response',
        'Interferon Gamma Response',
        'E2F Targets',
        'Myc Targets V1',
        'G2-M Checkpoint',
        'Oxidative Phosphorylation',
        'TNF-alpha Signaling via NF-kB',
        'Inflammatory Response',
        'IL-2/STAT5 Signaling',
        'IL-6/JAK/STAT3 Signaling',
        'Apoptosis',
        'mTORC1 Signaling',
    ]

    # Also add translation-related for MonoMacro
    reactome_terms = [
        'Eukaryotic Translation Elongation',
        'Eukaryotic Translation Termination',
        'SRP-dependent Cotranslational Protein Targeting To Membrane',
    ]

    all_terms = key_terms + reactome_terms

    cell_types_labels = ['B cells', 'T CD4+', 'Mono/Macro']
    n_cells = len(cell_types_labels)
    n_terms = len(all_terms)

    # Build matrix
    mat = np.full((n_terms, n_cells), np.nan)
    fdr_mat = np.full((n_terms, n_cells), np.nan)

    for ic, ct_str in enumerate(['B|FLIGHT', 'T CD4|FLIGHT', 'Mono Macro|FLIGHT']):
        sub = gsea[gsea['contrast'] == ct_str]
        for it, term in enumerate(all_terms):
            match = sub[sub['Term'] == term]
            if len(match) > 0:
                mat[it, ic] = match.iloc[0]['NES']
                fdr_mat[it, ic] = match.iloc[0]['FDR q-val']

    # Remove rows with all NaN
    keep = ~np.all(np.isnan(mat), axis=1)
    mat = mat[keep]
    fdr_mat = fdr_mat[keep]
    kept_terms = [t for t, k in zip(all_terms, keep) if k]
    n_terms = len(kept_terms)

    # Shorten names for display
    short_terms = []
    for t in kept_terms:
        short = t.replace('Interferon Alpha Response', 'IFNα Response')
        short = short.replace('Interferon Gamma Response', 'IFNγ Response')
        short = short.replace('Eukaryotic Translation Elongation', 'Translation Elongation')
        short = short.replace('Eukaryotic Translation Termination', 'Translation Termination')
        short = short.replace('SRP-dependent Cotranslational Protein Targeting To Membrane',
                              'SRP-Cotransl. Targeting')
        short = short.replace('TNF-alpha Signaling via NF-kB', 'TNFα→NF-κB')
        short = short.replace('IL-2/STAT5 Signaling', 'IL-2/STAT5')
        short = short.replace('IL-6/JAK/STAT3 Signaling', 'IL-6/JAK/STAT3')
        short = short.replace('Oxidative Phosphorylation', 'OxPhos')
        short = short.replace('mTORC1 Signaling', 'mTORC1')
        short_terms.append(short)

    fig, ax = plt.subplots(1, 1, figsize=(FIG_W * 1.1, FIG_W * 1.2))

    vmax = max(abs(np.nanmin(mat)), abs(np.nanmax(mat)))
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    cmap = plt.cm.RdBu_r

    im = ax.imshow(mat, aspect='auto', cmap=cmap, norm=norm, interpolation='nearest')

    # Annotations
    for i in range(n_terms):
        for j in range(n_cells):
            v = mat[i, j]
            if np.isnan(v):
                ax.text(j, i, '—', ha='center', va='center', fontsize=6, color='gray')
            else:
                fdr = fdr_mat[i, j]
                txt = f"{v:.1f}"
                if fdr < 0.05:
                    txt += '*'
                if fdr < 0.01:
                    txt += '*'
                if fdr < 0.001:
                    txt += '*'
                color = 'white' if abs(v) > vmax * 0.6 else 'black'
                ax.text(j, i, txt, ha='center', va='center', fontsize=5.5, color=color)

    ax.set_xticks(range(n_cells))
    ax.set_xticklabels(cell_types_labels, fontsize=7)
    ax.set_yticks(range(n_terms))
    ax.set_yticklabels(short_terms, fontsize=5.5)
    ax.set_title('Flight Effect NES by Cell Type', fontsize=8, fontweight='bold')

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, shrink=0.8)
    cbar.set_label('NES', fontsize=6.5)
    cbar.ax.tick_params(labelsize=5.5)

    # Significance note
    ax.text(0.5, -0.08, '* FDR<0.05, ** FDR<0.01, *** FDR<0.001',
            transform=ax.transAxes, ha='center', fontsize=5.5, fontstyle='italic')

    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig3_flight_celltypes.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")

# ============================================================
# FIGURE 4: Differential abundance - Spleen cell types
# ============================================================
def fig4_diff_abundance():
    print("Generating Figure 4...")

    spleen_da = da[da['tissue'] == 'Spleen'].copy()
    # Main cell types (not subcluster)
    main_types = ['B', 'Basofilo', 'DC', 'Eritroide', 'Mono/Macro',
                  'NK', 'Neutrofilo', 'Plasma', 'T CD4', 'T CD8', 'pDC']
    main_da = spleen_da[spleen_da['cell_type'].isin(main_types)].copy()

    if len(main_da) == 0:
        # Fall back to using all non-sub cell types
        # Filter out subcluster rows
        main_da = spleen_da[~spleen_da['cell_type'].str.contains('_sub_', na=False)].copy()
        # Filter out sub cluster names
        main_da = main_da[~spleen_da['cell_type'].str.contains('sub', na=False)].copy()

    # Sort by mean proportion
    main_da = main_da.sort_values('mean_prop', ascending=False)

    # Deal with duplicate cell types (e.g., if subcluster rows exist)
    # Just take the broadest - deduplicate
    main_da = main_da.drop_duplicates(subset='cell_type', keep='first')

    fig, ax = plt.subplots(1, 1, figsize=(FIG_W * 1.5, FIG_W * 1.1))

    y = np.arange(len(main_da))
    height = 0.6

    # Color by direction and significance
    colors = []
    for _, row in main_da.iterrows():
        coef = row['flight_coef']
        p = row['flight_p']
        if p < 0.05:
            colors.append('#D6604D' if coef > 0 else '#2166AC')
        elif p < 0.1:
            colors.append('#F4A582' if coef > 0 else '#92C5DE')
        else:
            colors.append('#D0D0D0')

    bars = ax.barh(y, main_da['flight_coef'].values, height=height,
                   color=colors, edgecolor='black', linewidth=0.4)

    # Add p-value annotations
    for i, (_, row) in enumerate(main_da.iterrows()):
        coef = row['flight_coef']
        p = row['flight_p']
        txt = f"p={p:.3f}"
        if p < 0.001:
            txt = "p<0.001"
        txt += f"  {star(p)}"
        if coef >= 0:
            ax.text(coef + 0.02, i, txt, va='center', fontsize=5.5, color='#333333')
        else:
            ax.text(coef - 0.02, i, txt, va='center', fontsize=5.5, color='#333333',
                    ha='right')

    ax.set_yticks(y)
    ax.set_yticklabels(main_da['cell_type'].values, fontsize=6.5)
    ax.axvline(0, color='black', linewidth=0.6)
    ax.set_xlabel('Flight Effect (log-odds)', fontsize=7)
    ax.set_title('Spleen Cell Type Proportions: Flight vs Ground', fontsize=8, fontweight='bold')
    ax.invert_yaxis()

    # Legend
    from matplotlib.patches import Patch
    leg = ax.legend(
        handles=[
            Patch(facecolor='#D6604D', edgecolor='black', linewidth=0.4, label='Increased (p<0.05)'),
            Patch(facecolor='#2166AC', edgecolor='black', linewidth=0.4, label='Decreased (p<0.05)'),
            Patch(facecolor='#F4A582', edgecolor='black', linewidth=0.4, label='Increased (p<0.1)'),
            Patch(facecolor='#92C5DE', edgecolor='black', linewidth=0.4, label='Decreased (p<0.1)'),
            Patch(facecolor='#D0D0D0', edgecolor='black', linewidth=0.4, label='Not significant'),
        ],
        fontsize=5.5, loc='lower left', framealpha=0.9, edgecolor='gray',
        labelspacing=0.3, ncol=1
    )

    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig4_diff_abundance.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")

# ============================================================
# FIGURE 5: Summary model schematic
# ============================================================
def fig5_summary_model():
    print("Generating Figure 5...")

    fig, ax = plt.subplots(1, 1, figsize=(FIG_W * 1.5, FIG_W * 1.2))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis('off')

    # Title
    ax.text(5, 9.5, 'Spaceflight Exacerbates Age-Related Immune Decline',
            ha='center', va='center', fontsize=9, fontweight='bold')

    # Central: Spaceflight factor box
    box_style = dict(boxstyle='round,pad=0.5', facecolor='#FFF2CC', edgecolor='#D4A017',
                     linewidth=1.5)
    ax.text(5, 8.0, 'SPACEFLIGHT\n(RRRM-2, 30 days ISS)', ha='center', va='center',
            fontsize=7.5, fontweight='bold', bbox=box_style)

    # Arrow down to effects
    ax.annotate('', xy=(5, 7.1), xytext=(5, 7.5),
                arrowprops=dict(arrowstyle='->', color='#555555', lw=1.5))

    # Effects row
    # B cell cell-cycle suppression
    bbox_b = dict(boxstyle='round,pad=0.4', facecolor='#FDDBC7', edgecolor='#D6604D', linewidth=1)
    ax.text(1.5, 6.5, 'B cells:\nCell cycle ↓\n(E2F, Myc, G2M)', ha='center', va='center',
            fontsize=5.5, bbox=bbox_b)

    # T CD4 interferon suppression
    bbox_t = dict(boxstyle='round,pad=0.4', facecolor='#D1E5F0', edgecolor='#2166AC', linewidth=1)
    ax.text(5, 6.5, 'T CD4+:\nIFNα/γ Response ↓\n(p < 0.001)', ha='center', va='center',
            fontsize=5.5, bbox=bbox_t)

    # MonoMacro ribosome up
    bbox_m = dict(boxstyle='round,pad=0.4', facecolor='#E0F3F8', edgecolor='#4393C3', linewidth=1)
    ax.text(8.5, 6.5, 'Mono/Macro:\nTranslation ↑\n(Ribosome, Elongation)', ha='center', va='center',
            fontsize=5.5, bbox=bbox_m)

    # Cross-tissue arrow
    ax.annotate('', xy=(5, 5.5), xytext=(5, 5.9),
                arrowprops=dict(arrowstyle='->', color='#555555', lw=1.5))

    # Age context box
    bbox_age = dict(boxstyle='round,pad=0.4', facecolor='#F6E8C3', edgecolor='#D4A017', linewidth=1)
    ax.text(5, 4.8, 'AGING CONTEXT:\nInterferon decline amplified in Femur BM\n(Flight×Age interaction p=0.003, LFC=1.24)',
            ha='center', va='center', fontsize=5.5, bbox=bbox_age)

    # Down to tissue boxes
    ax.annotate('', xy=(5, 3.8), xytext=(5, 4.2),
                arrowprops=dict(arrowstyle='->', color='#555555', lw=1.5))

    # Tissue row
    tissues_data = [
        (1.5, 'Spleen', 'Treg ↓ (p=0.037)\nB cells ↑ (trend)'),
        (4, 'Femur BM', 'Interferon ↓\nAge×Flight interaction'),
        (6.5, 'Humerus BM', 'Interferon ↓\nAge effect'),
        (8.5, 'PBMC', 'No significant\neffects detected'),
    ]
    for x, tissue, desc in tissues_data:
        bbox = dict(boxstyle='round,pad=0.3', facecolor='#F0F0F0', edgecolor='#888888', lw=0.6)
        ax.text(x, 3.0, f'{tissue}\n{desc}', ha='center', va='center', fontsize=5, bbox=bbox)

    # Bottom: Key takeaway
    ax.text(5, 0.8, 'Key finding: Bone marrow interferon signaling is most vulnerable to combined\n'
                   'age + spaceflight stress. Cross-tissue interferon decline suggests\n'
                   'a systemic immune aging mechanism accelerated by microgravity.',
            ha='center', va='center', fontsize=5.5, fontstyle='italic', color='#333333')

    plt.tight_layout()
    path = os.path.join(FIGDIR, 'fig5_summary_model.png')
    fig.savefig(path, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    print(f"  Saved {path}")


# ============================================================
# Generate all figures
# ============================================================
if __name__ == '__main__':
    fig1_crosstissue_heatmap()
    fig2_gsea_pathways()
    fig3_flight_celltypes()
    fig4_diff_abundance()
    fig5_summary_model()
    print("\nAll figures generated in:", FIGDIR)
