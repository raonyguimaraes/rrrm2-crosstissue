# Cross-Tissue Single-Cell Analysis of Spaceflight and Aging in RRRM-2

**Spaceflight Accelerates Age-Related Interferon Decline in Bone Marrow: A Cross-Tissue Single-Cell Analysis of the RRRM-2 Mission**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

## Overview

This repository contains the complete analysis code for a cross-tissue single-cell RNA sequencing study of 32 mice from the NASA Rodent Research Reference Mission-2 (RRRM-2), comparing 30-day ISS-flown animals to ground controls across four immune compartments (spleen, femur bone marrow, humerus bone marrow, PBMCs).

### Key findings:
- Aging drives significant interferon pathway decline across bone marrow and spleen
- Spaceflight amplifies age-related interferon decline in femur bone marrow (flight×age interaction, p = 0.003)
- Independent BM analysis confirms interferon aging decline at single-gene resolution (Irf7, Stat1, Stat2, Mx1, etc.)
- 577 flight-associated genes identified in BM progenitor cells (Cd34+/Mpo+)
- No significant cell-type-specific flight effects after quality control in spleen

## Repository Structure

```
rrrm2-crosstissue/
├── scripts/           # Analysis scripts
│   ├── download.py              # OSDR data download
│   ├── run_analysis.py          # Main spleen analysis (module scores, DE, GSEA)
│   ├── generate_figures.py      # Original figure generation
│   ├── generate_figures_v2.py   # Updated figure generation
│   ├── step1_load_qc_bm.py      # BM data loading and QC
│   ├── step2_integrate_annotate_bm.py  # BM scVI integration + annotation
│   ├── step4_deseq2_bm.py       # BM DESeq2 analysis
│   ├── step5_joint_embedding.py # Joint spleen+BM embedding
│   └── step6_module_scores.py   # Cross-tissue module scores
├── results/          # Analysis outputs
├── docker/           # Docker configuration
├── manuscript.md     # Current manuscript draft
└── requirements.txt  # Python dependencies
```

## Data Access

All sequencing data are available through NASA's GeneLab Open Science Data Repository:

| Study | Tissue | OSDR Link |
|-------|--------|-----------|
| OSD-402 | Femur Bone Marrow | [OSD-402](https://osdr.nasa.gov/bio/repo/data/studies/OSD-402) |
| OSD-403 | Humerus Bone Marrow | [OSD-403](https://osdr.nasa.gov/bio/repo/data/studies/OSD-403) |
| OSD-404 | PBMCs | [OSD-404](https://osdr.nasa.gov/bio/repo/data/studies/OSD-404) |
| OSD-405 | Spleen | [OSD-405](https://osdr.nasa.gov/bio/repo/data/studies/OSD-405) |

## Reproducibility

### With Docker

```bash
cd docker
docker build -t rrrm2-crosstissue .
docker run --rm -v $(pwd)/../data:/app/data rrrm2-crosstissue python3 scripts/run_analysis.py
```

### With conda

```bash
conda env create -f environment.yml
conda activate rrrm2-crosstissue
python3 scripts/run_analysis.py
```

## Citation

If you use this code or data, please cite:

[Preprint DOI - coming soon]

## License

MIT License - see LICENSE file for details.
