# OSD-405 Spleen Analysis Summary

**Dataset**: 107133 cells, 28432 genes (mouse)
**Cell types**: B, B_lowQ, Basofilo, DC, Eritroide, Mono/Macro, NK, Neutrofilo, Plasma, Progenitor, T CD4, T_CD8, pDC
**Conditions**: Flight (Flight=58609, Ground=48524)
**Age**: Old=56233, Young=50900

## Module Score Analysis
### B
- **IFN_Alpha** | Flight_vs_Ground: FC=-0.0067 (p_adj=1.31e-03)
- **IFN_Alpha** | Old_vs_Young: FC=-0.0085 (p_adj=3.94e-04)
- **IFN_Gamma** | Flight_vs_Ground: FC=+0.0329 (p_adj=4.41e-26)
- **E2F_Targets** | Flight_vs_Ground: FC=-0.0467 (p_adj=4.93e-34)
- **TNFa_NFkB** | Flight_vs_Ground: FC=+0.0181 (p_adj=5.57e-17)
### B_lowQ
- **IFN_Alpha** | Old_vs_Young: FC=-0.0197 (p_adj=3.72e-02)
### Eritroide
- **IFN_Alpha** | Old_vs_Young: FC=-0.1587 (p_adj=1.01e-236)
- **IFN_Gamma** | Flight_vs_Ground: FC=+0.1000 (p_adj=3.61e-64)
- **IFN_Gamma** | Old_vs_Young: FC=+0.1488 (p_adj=1.57e-235)
- **Inflammatory** | Old_vs_Young: FC=+0.0195 (p_adj=7.64e-12)
- **E2F_Targets** | Flight_vs_Ground: FC=-0.1202 (p_adj=9.39e-64)
- **E2F_Targets** | Old_vs_Young: FC=-0.0573 (p_adj=1.22e-96)
- **TNFa_NFkB** | Flight_vs_Ground: FC=+0.0306 (p_adj=3.23e-18)
- **TNFa_NFkB** | Old_vs_Young: FC=+0.0434 (p_adj=3.05e-59)
- **Apoptosis** | Flight_vs_Ground: FC=+0.0145 (p_adj=1.42e-03)
### Mono/Macro
- **Inflammatory** | Flight_vs_Ground: FC=-0.0057 (p_adj=1.34e-03)
- **TNFa_NFkB** | Flight_vs_Ground: FC=-0.0058 (p_adj=1.59e-02)
### Plasma
- **IFN_Alpha** | Old_vs_Young: FC=-0.0133 (p_adj=1.16e-02)
- **IFN_Gamma** | Old_vs_Young: FC=+0.0202 (p_adj=2.29e-04)
- **E2F_Targets** | Old_vs_Young: FC=-0.0095 (p_adj=1.16e-02)
### Progenitor
- **Inflammatory** | Old_vs_Young: FC=+0.0053 (p_adj=2.45e-02)
### T CD4
- **IFN_Alpha** | Flight_vs_Ground: FC=-0.0107 (p_adj=2.58e-02)
- **Inflammatory** | Flight_vs_Ground: FC=-0.0068 (p_adj=1.57e-03)
- **E2F_Targets** | Old_vs_Young: FC=+0.0163 (p_adj=2.90e-21)
- **TNFa_NFkB** | Flight_vs_Ground: FC=-0.0094 (p_adj=9.40e-03)
- **TNFa_NFkB** | Old_vs_Young: FC=-0.0048 (p_adj=4.58e-02)
- **Apoptosis** | Old_vs_Young: FC=-0.0071 (p_adj=1.16e-02)

## Differential Abundance
- **Eritroide** depleted in flight=Ground (prop=0.0322, OR=0.247, p_adj=0.00e+00)
- **Eritroide** enriched in flight=Flight (prop=0.1188, OR=4.048, p_adj=0.00e+00)
- **Neutrofilo** enriched in flight=Ground (prop=0.1834, OR=1.321, p_adj=1.83e-62)
- **Neutrofilo** depleted in flight=Flight (prop=0.1453, OR=0.757, p_adj=1.83e-62)
- **Mono/Macro** enriched in flight=Ground (prop=0.2485, OR=1.263, p_adj=1.36e-56)
- **Mono/Macro** depleted in flight=Flight (prop=0.2075, OR=0.792, p_adj=1.36e-56)
- **B** depleted in flight=Ground (prop=0.1511, OR=0.772, p_adj=3.57e-55)
- **B** enriched in flight=Flight (prop=0.1873, OR=1.295, p_adj=3.57e-55)
- **T_CD8** enriched in flight=Ground (prop=0.0324, OR=1.617, p_adj=5.68e-35)
- **T_CD8** depleted in flight=Flight (prop=0.0203, OR=0.618, p_adj=5.68e-35)
- **Eritroide** enriched in age=Old (prop=0.0891, OR=1.316, p_adj=2.18e-32)
- **Eritroide** depleted in age=Young (prop=0.0691, OR=0.760, p_adj=2.18e-32)
- **Progenitor** enriched in flight=Ground (prop=0.0801, OR=1.236, p_adj=7.47e-19)
- **Progenitor** depleted in flight=Flight (prop=0.0658, OR=0.809, p_adj=7.47e-19)
- **pDC** enriched in flight=Ground (prop=0.0570, OR=1.266, p_adj=5.14e-17)
- **pDC** depleted in flight=Flight (prop=0.0455, OR=0.790, p_adj=5.14e-17)
- **Mono/Macro** depleted in age=Old (prop=0.2176, OR=0.904, p_adj=2.67e-11)
- **Mono/Macro** enriched in age=Young (prop=0.2354, OR=1.107, p_adj=2.67e-11)
- **B_lowQ** enriched in age=Old (prop=0.0121, OR=1.371, p_adj=8.04e-07)
- **B_lowQ** depleted in age=Young (prop=0.0089, OR=0.729, p_adj=8.04e-07)
- **Plasma** enriched in age=Old (prop=0.0374, OR=1.183, p_adj=1.88e-06)
- **Plasma** depleted in age=Young (prop=0.0318, OR=0.845, p_adj=1.88e-06)
- **DC** enriched in flight=Ground (prop=0.0543, OR=1.135, p_adj=8.67e-06)
- **DC** depleted in flight=Flight (prop=0.0481, OR=0.881, p_adj=8.67e-06)
- **T CD4** enriched in age=Old (prop=0.1092, OR=1.092, p_adj=2.61e-05)
- **T CD4** depleted in age=Young (prop=0.1009, OR=0.915, p_adj=2.61e-05)
- **Plasma** enriched in flight=Ground (prop=0.0374, OR=1.154, p_adj=2.75e-05)
- **Plasma** depleted in flight=Flight (prop=0.0325, OR=0.867, p_adj=2.75e-05)
- **Basofilo** depleted in flight=Flight (prop=0.0085, OR=0.773, p_adj=5.11e-05)
- **Basofilo** enriched in flight=Ground (prop=0.0110, OR=1.293, p_adj=5.11e-05)
- **T CD4** enriched in flight=Flight (prop=0.1085, OR=1.081, p_adj=1.28e-04)
- **T CD4** depleted in flight=Ground (prop=0.1012, OR=0.925, p_adj=1.28e-04)
- **Progenitor** depleted in age=Old (prop=0.0698, OR=0.926, p_adj=2.41e-03)
- **Progenitor** enriched in age=Young (prop=0.0750, OR=1.080, p_adj=2.41e-03)
- **pDC** enriched in age=Young (prop=0.0529, OR=1.091, p_adj=3.17e-03)
- **pDC** depleted in age=Old (prop=0.0487, OR=0.916, p_adj=3.17e-03)
- **B** depleted in age=Old (prop=0.1679, OR=0.956, p_adj=8.64e-03)
- **B** enriched in age=Young (prop=0.1743, OR=1.046, p_adj=8.64e-03)

## DESeq2 Differential Expression
### B — AGE
- 4 sig genes (2 ↑, 2 ↓)
- Top up: Cdk14, ENSMUSG00000079808
- Top down: Irf7, Oasl1
### B — FLIGHT
- 1 sig genes (0 ↑, 1 ↓)
- Top down: Zbtb32
### B — INTERACTION
- 0 sig genes (0 ↑, 0 ↓)
### B_lowQ — AGE
- 0 sig genes (0 ↑, 0 ↓)
### B_lowQ — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### Basofilo — AGE
- 0 sig genes (0 ↑, 0 ↓)
### Basofilo — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### DC — AGE
- 0 sig genes (0 ↑, 0 ↓)
### DC — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### Eritroide — AGE
- 0 sig genes (0 ↑, 0 ↓)
### Eritroide — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### Eritroide — INTERACTION
- 0 sig genes (0 ↑, 0 ↓)
### Mono_Macro — AGE
- 0 sig genes (0 ↑, 0 ↓)
### Mono_Macro — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### Mono_Macro — INTERACTION
- 0 sig genes (0 ↑, 0 ↓)
### NK — AGE
- 0 sig genes (0 ↑, 0 ↓)
### NK — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### Neutrofilo — AGE
- 0 sig genes (0 ↑, 0 ↓)
### Neutrofilo — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### Neutrofilo — INTERACTION
- 0 sig genes (0 ↑, 0 ↓)
### Plasma — AGE
- 1 sig genes (1 ↑, 0 ↓)
- Top up: C1qb
### Plasma — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### Progenitor — AGE
- 0 sig genes (0 ↑, 0 ↓)
### Progenitor — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### T_CD4 — AGE
- 11 sig genes (10 ↑, 1 ↓)
- Top up: Nav2, Maf, Casp4, Izumo1r, Ctla4, Tnfrsf4, Nt5e, Cdk6
- Top down: Lef1
### T_CD4 — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### T_CD4 — INTERACTION
- 0 sig genes (0 ↑, 0 ↓)
### T_CD8 — AGE
- 0 sig genes (0 ↑, 0 ↓)
### T_CD8 — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)
### pDC — AGE
- 0 sig genes (0 ↑, 0 ↓)
### pDC — FLIGHT
- 0 sig genes (0 ↑, 0 ↓)

## RNA Velocity
- No spliced/unspliced data in this h5ad
- Requires STARsolo output with separate spliced/unspliced matrices
- To enable: reload from .loom files or merge spliced/unspliced into layers

## CellChat / Cell-Cell Communication
- Python CellChat not installed (requires R/Seurat)
- R-based CellChat analysis script generated above
- Alternative: LIANA (Python) or CellPhoneDB

## Key Observations
(Fill in after reviewing numerical results)