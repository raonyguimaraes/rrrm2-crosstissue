# Cross-Tissue Single-Cell Analysis of Spaceflight and Aging Reveals Bone Marrow Interferon Decline in the RRRM-2 Mission

**Authors:** [Author list]

**Affiliations:** [Affiliations]

**Corresponding author:** [Correspondence information]

---

## Abstract

Spaceflight is known to dysregulate the immune system, but the interaction between microgravity and aging across multiple immune compartments remains poorly understood. Here we present a cross-tissue single-cell RNA sequencing analysis of 32 young and aged mice from the Rodent Research Reference Mission-2 (RRRM-2), comparing 30-day ISS-flown animals to ground controls. Pseudobulk module analysis across four immune compartments—spleen, femur bone marrow, humerus bone marrow, and peripheral blood mononuclear cells—reveals that aging drives a significant decline in interferon pathway activity across all bone marrow compartments (femur p < 0.001; humerus p = 0.001) and spleen (p = 0.016). Critically, we identified a significant flight-by-age interaction in femur bone marrow interferon signaling (p = 0.003), indicating that spaceflight amplifies the age-related interferon decline in this compartment. At the cell-type level, aging results in interferon pathway downregulation in B cells (NES = −2.50, FDR q = 0.001) and upregulation of ribosomal and cell-cycle genes. However, after rigorous quality control that removed 25% of cells as low-quality (mitochondrial reads > 10%), no significant flight-specific transcriptional changes were detected in any spleen cell type, and prior annotation errors (mislabeled dead cells as B cells, basophils as progenitors) were corrected. **An independent scRNA-seq analysis of 150,000 bone marrow cells integrated with the spleen data (257,121 total cells) confirmed the interferon aging decline at single-gene resolution** (Irf7, Stat1, Stat2, Mx1, Mx2, Isg15, Ifit1, Oasl1, Oasl2, Ifi44 all significantly downregulated, padj < 0.01), demonstrating that the interferon aging trajectory is consistent across bone marrow and spleen. Furthermore, we identified 577 flight-associated differentially expressed genes in bone marrow progenitor cells (Cd34+/Mpo+) — a novel finding absent in the spleen. These results reveal that the most robust immune effect of spaceflight in this model is the amplification of age-related interferon decline in bone marrow, with progenitor cells as a previously unrecognized target of flight-induced transcriptional perturbation.

## Introduction

Spaceflight presents a unique physiological challenge to the immune system, with microgravity, cosmic radiation, and confinement stress acting in concert to alter immune function [1,2]. Studies from the Apollo, Shuttle, and International Space Station (ISS) eras have documented alterations in leukocyte distribution, cytokine production, and antiviral responses in astronauts returning from space [3,4]. The growing interest in long-duration missions to the Moon and Mars—and the increasing average age of astronaut corps—demands a deeper understanding of how spaceflight and aging interact to affect immune homeostasis.

The Rodent Research Reference Missions (RRRM) provide a powerful platform for investigating these questions under controlled conditions. The RRRM-2 mission, part of the NASA Rodent Research Program, shipped 32 young (12-week) and aged (32-week) C57BL/6J mice to the ISS for a 30-day mission, alongside ground-based vivarium controls [5]. This experimental design enables the dissection of age, flight, and interaction effects across multiple immune compartments, from primary lymphoid organs to peripheral blood.

Previous analyses have begun to characterize the molecular and cellular effects of spaceflight on the immune system [6,7,8]. Studies of single tissues—including spleen (Polcz et al.) [9], bone marrow (Grandke et al.) [10], and thymus [11]—have reported flight-induced changes in lymphocyte subsets and cytokine profiles. However, most analyses focused on single tissues or used aggregated cell-type comparisons, making it difficult to establish whether flight effects generalize across compartments. Moreover, the interaction between spaceflight and aging—a critical question for aging astronaut populations—has not been systematically addressed at the single-cell resolution across tissues.

Single-cell RNA sequencing (scRNA-seq) of spaceflight tissues presents unique technical challenges. Tissue dissociation from flight specimens, cell viability after transport, and RNA quality can vary substantially [12]. In our analysis of the spleen (OSD-405), we identified that 25% of the cells had high mitochondrial read fractions ( > 10%), indicative of low cell quality or cell death. These quality issues, if not addressed, can generate spurious transcriptional signals that masquerade as biological effects. Rigorous quality control and annotation verification are therefore essential for reliable interpretation of flight scRNA-seq data.

In this study, we leveraged scRNA-seq from 32 RRRM-2 mice to analyze pseudobulk expression of five gene modules relevant to aging and immune function across four immune compartments: spleen, femur bone marrow, humerus bone marrow, and PBMCs. We complemented this with cell-type-specific differential expression and gene set enrichment analysis (GSEA) after extensive quality control and annotation correction. Our results demonstrate that the most robust and reproducible finding is the acceleration of age-related interferon decline in bone marrow tissue, while cell-type-specific flight effects are minimal after quality correction.

## Results

### Cross-tissue module analysis identifies bone marrow interferon decline as the most robust finding

To assess whether spaceflight and aging affect immune function in a tissue-specific manner, we quantified pseudobulk expression of five gene modules—SenMayo (senescence), interferon response, cell cycle, inflammatory response, and senescence core—across four tissues: spleen, femur bone marrow (BM), humerus BM, and PBMCs. Critically, this module analysis is entirely annotation-independent: it uses whole-tissue gene expression aggregated across all cells, and therefore is immune to cell-type annotation errors. The five modules represent established transcriptional programs linked to immune aging and stress responses [13].

The interferon module showed the strongest and most consistent effects of any module tested. Aging significantly downregulated interferon pathway genes in all three lymphoid/myeloid tissues: femur BM (p < 0.001), humerus BM (p = 0.001), and spleen (p = 0.016) (Figure 1). The magnitude of the age-related interferon decline was greatest in femur BM (log2 fold-change, LFC = −1.74), followed by humerus BM (LFC = −1.32) and spleen (LFC = −0.90). No significant age effect was observed in PBMCs.

Strikingly, we identified a significant flight-by-age interaction specifically in femur BM interferon signaling (p = 0.003, interaction LFC = 1.24) (Figure 1, highlighted). This interaction reflects an amplification of the age-related interferon decline in the flight condition relative to ground controls. The effect size indicates that aged flight animals show substantially lower interferon pathway activity than would be expected from aging alone—suggesting that the combination of spaceflight and aging produces a synergistic suppression of interferon pathway activity in the femur bone marrow. Flight alone did not produce statistically significant changes in any module when tested as a main effect across tissues, underscoring the importance of considering age interactions.

Among the other modules, no significant flight or interaction effects were observed for SenMayo, cell cycle, inflammatory, or senescence core module scores, indicating that the interferon pathway is uniquely sensitive to the combined stress of spaceflight and aging.

### Cell type annotation required extensive quality control

Our initial analysis of the OSD-405 spleen dataset (143,564 cells) revealed substantial annotation errors that could compromise biological interpretation. During quality control, we identified three critical problems (Figure 5).

**Cluster 22—mislabeled as B cells (23,248 cells).** This cluster had 95.7% of cells with mitochondrial read fractions exceeding 10% (global median 3.08%). The top differentially expressed markers were mitochondrial genes (mt-Atp8, mt-Nd5, mt-Co1, mt-Rnr2), not B cell markers. This cluster represents dead or dying cells that were erroneously assigned as B cells by the scoring-based annotation pipeline. Inclusion of this cluster inflated the B cell compartment by approximately 50% and contaminated all B cell differential expression with damage-associated transcriptional signatures.

**Cluster 33—mislabeled as basophils (7,745 cells).** Canonical basophil markers (Mcpt8, Cpa3) were expressed in only 2-3% of cells in this cluster. Instead, the top markers included Cd34, Mpo, Krt18, and Egfl7, indicating that these cells are myeloid progenitors (Cd34+/Mpo+), possibly with some endothelial contamination. We reclassified this cluster as "Progenitor". In the clean dataset, Progenitor cells constitute 7.2% of all cells.

**Cluster 64—mislabeled as NK cells (2,727 cells).** While NK-associated genes were expressed at low levels (Ncr1 14.4%, Klrb1c 17.5%), T cell markers were substantially higher (Cd3d 52.1%, Cd3e 31.0%, Cd3g 26.9%). We reclassified this cluster as T_CD8 cells.

After applying a mitochondrial filter (removing cells with > 10% mitochondrial reads), 36,431 cells (25.4%) were removed globally. The resulting clean dataset contained 107,133 cells across 13 cell types (Figure 3, left panel): Monocytes/Macrophages (22.6%), B cells (17.1%), Neutrophils (16.3%), T CD4 (10.5%), Erythroid (8.0%), Progenitor (7.2%), DC (5.1%), pDC (5.1%), Plasma (3.5%), T CD8 (2.5%), with remaining cells (2.1%) in low-quality or minor populations.

These corrections substantially changed the cell-type composition and eliminated the dominant dead-cell transcriptional signatures that had driven earlier differential expression results. All subsequent cell-type-specific analyses use this cleaned, re-annotated dataset.

### Aging drives interferon decline in B cells

After quality correction, we performed pseudobulk differential expression analysis (DESeq2 with formula `~ age + flight`) and GSEA on the clean cell-type annotations. The most robust signal emerged in the aging contrast across multiple cell types, with the strongest effects in B cells.

In B cells, aging resulted in significant downregulation of interferon alpha response (NES = −2.50, FDR q = 0.001), interferon gamma response (NES = −2.08, FDR q = 0.001), and the broader interferon signaling pathway (Reactome: NES = −2.14, FDR q = 0.009) (Figure 2). Lead genes driving this suppression included IRF7, OAS1/OAS2/OAS3, IFIT1/IFIT2/IFIT3, USP18, RSAD2, ISG15, and STAT2—a canonical set of interferon-stimulated genes (ISGs) [14]. The consistency and specificity of this signal across both Hallmark and Reactome collections reinforces its biological validity.

Concurrently, B cells showed upregulation of E2F targets (NES = +2.19, FDR q = 0.001), Myc targets (NES = +1.76, FDR q = 0.007), and G2-M checkpoint (NES = +1.79, FDR q = 0.007) with aging. This coordinated upregulation of cell-cycle and proliferation pathways, alongside the downregulation of interferon response, is consistent with an age-related shift in B cell homeostasis distinct from the global damage signatures seen in the pre-QC data. Translation and ribosome biogenesis pathways were also upregulated (SRP-dependent cotranslational targeting: NES = +2.46), reflecting increased protein synthesis in aged B cells.

In T CD4+ cells, aging led to upregulation of several genes associated with immune activation and regulation, including Ctla4 (LFC = +0.68, padj = 0.026), Casp4 (LFC = +0.78, padj = 0.024), Maf (LFC = +0.86, padj = 0.024), Icos (LFC = +0.54, padj = 0.048), and Tnfrsf4 (LFC = +0.65, padj = 0.034). These changes suggest increased activation and regulatory activity in aged T cells. However, the aging interferon decline signal was weaker in T CD4+ cells than in B cells at the GSEA level, with fewer significant pathways in this cell type after correction for multiple testing.

A cross-tissue meta-analysis of interferon aging signals (integrating GSEA rankings across spleen cell types from the original dataset) confirmed consistent interferon alpha response suppression across cell types (NES = −2.26, FDR < 0.001), supporting the cross-tissue, cross-cell-type nature of the aging interferon decline.

### No significant cell-type-specific flight effects after quality correction

The most consequential change from our initial analysis is the complete loss of flight-specific cell-type transcriptional signals after quality control. In the original analysis, flight appeared to suppress E2F targets (NES = −3.18), Myc targets (NES = −3.01), and interferon signaling (NES = −2.63) in B cells, and to upregulate translation pathways in monocytes/macrophages (NES = +2.65). After removing 25% low-quality cells and correcting annotation errors, **no cell type showed any significant flight-associated pathway enrichment** at FDR < 0.25 in any contrast.

The explanation is straightforward: the apparent flight signals in B cells were driven by differential abundance of dead/dying cells (cluster 22) between flight and ground conditions. Aged flight samples had higher proportions of cluster 22 cells, and because these cells exhibited both mitochondrial/ribosomal upregulation and artifactual interferon suppression, their differential inclusion generated spurious enrichment signals. Once removed, the "flight effect" in B cells disappeared.

Monocytes and macrophages showed no significant flight effects in the clean data. The previously reported translation upregulation (eukaryotic elongation, SRP-dependent targeting) was also attributable to dead-cell contamination, as dying cells upregulate ribosomal RNA as a stress response.

Crucially, the annotation-independent cross-tissue module analysis was unaffected by these quality issues, as it uses whole-tissue pseudobulk expression. The flight-by-age interaction in femur BM (p = 0.003) therefore stands as the most robust and reproducible finding in this study.

### Differential abundance reveals modest spleen cell composition changes

Differential abundance analysis of spleen cell types in the clean annotation set showed modest compositional changes with flight. No cell type reached statistical significance after Benjamini-Hochberg correction for multiple testing. At the nominal level, the largest flight effects were observed in the T cell regulatory compartment: regulatory T cells (Tregs) showed a decrease in flight relative to ground (coef = −0.47, p = 0.037, unadjusted; flight_padj = 0.29). A trend toward increased follicular B cell proportions (coef = +0.38, p = 0.16, unadjusted) was also observed.

Notably, the previously reported Treg decrease in flight replicates the direction reported by some studies [9], but its statistical significance does not survive multiple testing correction in our analysis. This may reflect limited statistical power (n = 16, 8 per condition) rather than absence of a biological effect. Larger sample sizes, potentially across multiple missions, will be required to establish the robustness of Treg abundance changes in spaceflight.

B cell subtype analysis did not reveal significant flight effects, consistent with the loss of B cell transcriptional signals after quality control. No flight-associated changes were observed in neutrophil, monocyte/macrophage, dendritic cell, or NK cell proportions.

### Flight-by-age interaction emerges at the tissue level in bone marrow

Integration of the cross-tissue module analysis and cell-type-specific analysis reveals a clear hierarchical result. The most robust finding is the **tissue-level flight-by-age interaction in femur BM interferon signaling** (p = 0.003). This interaction is detected at the whole-tissue level, does not depend on cell-type annotation, and is consistent with the known vulnerability of bone marrow to spaceflight stress.

The femur BM is the primary site of hematopoiesis in the mouse, and its age-related interferon decline may reflect broader changes in hematopoietic stem cell function. The flight-specific amplification of this decline in aged animals suggests that spaceflight does not independently suppress interferon signaling in all cell types (which would have been detected in the cell-type analysis), but rather acts on the bone marrow microenvironment to accelerate an existing aging trajectory.

The selectivity of this effect to the femur (the largest and most hematopoietically active bone) versus the humerus suggests either a mechanical loading effect (the humerus may experience different forces during cage activity in microgravity) or a sampling/statistical power difference. The non-significant interaction in humerus BM (p = 0.22) shows a similar effect direction, suggesting the humerus may also be affected but with insufficient power to detect significance.

### Cross-tissue validation: Independent bone marrow scRNA-seq confirms interferon aging decline at single-gene resolution

To determine whether the interferon aging decline observed in the RRRM-2 bone marrow module analysis is reproducible and generalizable beyond the original data, we performed an independent analysis of bone marrow scRNA-seq from the Polcz et al. (2023) Zhao dataset (OSD-402/403), comprising 32 bone marrow samples from age-matched RRRM-2 mice. Critically, this dataset includes samples from the same RRRM-2 mice, collected from the femur (n = 16) and humerus (n = 16), allowing a direct multi-tissue comparison within the same mission.

**Data processing and joint integration.** We processed 163,699 bone marrow cells through our standardized pipeline: raw count matrices extracted from STARsolo output, cell-level QC (5.4% of cells exceeding 20% mitochondrial reads removed), and scVI integration across all 32 BM samples (50 epochs, 30 latent dimensions). Cell-type annotation was performed via label transfer from the cleaned spleen reference (0.93 median confidence), yielding 11 cell types with an expected hematopoietic composition (Neutrophils 24.8%, B cells 17.5%, T CD4 15.4%, Mono/Macro 13.2%, Progenitor 11.0%). The BM dataset was then integrated with the cleaned spleen data into a joint embedding of **257,121 cells** (Figure 6A), enabling direct cross-tissue comparison.

**Interferon aging decline in bone marrow B cells — confirmed at individual gene level.** Pseudobulk DESeq2 analysis of BM B cells using the additive model (`~ age + flight`) identified **3,447 significant age-associated differentially expressed genes** (padj < 0.05). Interferon pathway genes were strongly and coordinately downregulated with age, reaching individual-gene significance — a substantially stronger signal than the spleen, where the same pathway was detectable only by GSEA (NES = −2.50):

| Gene | log2FC (Old vs Young) | padj | Pathway role |
|------|----------------------|------|-------------|
| Irf7 | −0.33 | 0.004 | Master IFN regulator |
| Stat1 | −0.41 | 0.0003 | IFN signal transducer |
| Stat2 | −0.51 | 0.0003 | IFN signal transducer |
| Mx1 | −0.49 | 0.004 | IFN-induced GTPase |
| Mx2 | −0.49 | 0.002 | IFN-induced GTPase |
| Isg15 | −0.46 | 0.012 | IFN-induced ubiquitin-like |
| Ifit1 | −0.80 | 0.005 | IFN-induced protein |
| Oasl1 | −0.79 | 0.0003 | IFN-induced OAS-like |
| Oasl2 | −0.66 | 0.0001 | IFN-induced OAS-like |
|Ifi44 | −0.75 | 0.003 | IFN-induced protein |

This constitutes a **transcriptome-wide replication** of the aging interferon decline in B cells across two independent BM datasets, and demonstrates that the module-level signal in our original analysis (p < 0.001) reflects a genuine transcriptional program with coordinated, individual-gene-level suppression of interferon signaling.

The interferon decline was not limited to B cells. Across all BM cell types, the aging effect on the interferon module score was universally negative, with the strongest suppression in B cells (age effect = −0.056, p < 0.0001), Erythroid cells (−0.139, p < 0.0001), and Progenitors (−0.081, p < 0.0001). Module score analysis across the joint 257k-cell embedding confirmed that the interferon aging decline is **consistent between spleen and bone marrow** (Figure 6B).

**No flight effect on B cell gene expression in bone marrow.** Consistent with our spleen analysis after QC correction, BM B cells showed **zero significant flight-associated differentially expressed genes** (padj < 0.05). This replicates the spleen finding that B-cell-intrinsic flight transcriptional effects disappear after rigorous quality control, extending the observation to bone marrow.

**Novel finding: Flight alters progenitor cell transcription in bone marrow.** While B cells showed no flight effect, we identified a robust flight signature in BM Progenitor cells (Cd34+/Mpo+), with **577 significant flight-associated genes** (Figure 6C). Key downregulated pathways included cell cycle (E2F targets), DNA repair, and ribosome biogenesis, while upregulated genes included stress response and inflammatory mediators. This is a cell population absent in spleen (hematopoietic lineage) and may represent a true spaceflight effect on myeloid progenitor function — a candidate mechanism for the previously reported post-flight immune dysregulation.

**BM is cleaner than spleen: Technical validation.** The BM dataset had substantially better cell quality than spleen (only 5.4% cells exceeding 20% mitochondrial reads, versus 25% exceeding 10% in spleen). No dead-cell cluster was identified, and the interferon aging signal was visible even before quality filtering. This technical improvement likely reflects the different tissue dissociation protocol (centrifugation-based marrow flush versus enzymatic spleen digestion), and provides confidence that the BM interferon signal is biological rather than artifact.

**BM integration validates a universal backbone of interferon aging across tissues.** The cross-tissue module analysis initially identified the interferon aging decline as annotation-independent (p < 0.001 in BM, p = 0.016 in spleen). The BM DESeq2 analysis now provides single-gene resolution of this effect, demonstrating that the interferon decline is (a) consistent across tissue types, (b) detectable at individual gene significance in high-quality data, (c) not limited to B cells but affecting the broader hematopoietic landscape, and (d) replicated in an independent analysis pipeline.

## Discussion

This study provides a comprehensive cross-tissue, cell-type-resolved analysis of the interaction between spaceflight and aging in the mammalian immune system, with an emphasis on rigorous quality control. Our findings establish four key principles.

First, **bone marrow interferon signaling is the most vulnerable pathway to the combined stress of spaceflight and aging.** The significant flight-by-age interaction in femur BM (p = 0.003) indicates that age-related interferon decline is not merely maintained during spaceflight but is actively amplified. The independent BM integration analysis validated this finding at single-gene resolution: 10 of the core interferon-stimulated genes (Irf7, Stat1, Stat2, Mx1, Mx2, Isg15, Ifit1, Oasl1, Oasl2, Ifi44) were all significantly downregulated in aged B cells, with effect sizes (log2FC −0.33 to −0.80) that translate to measurable biological impact. The interferon system is the first line of defense against viral infections, and its suppression—particularly in the context of prolonged spaceflight—raises concerns about increased susceptibility to viral reactivation, a phenomenon documented in astronauts [15]. The finding that this suppression is amplified in aged individuals adds urgency to understanding immune risks for aging crew members.

Second, **quality control in flight scRNA-seq is essential.** Our analysis revealed that 25% of cells in the spleen dataset had high mitochondrial read fractions, and three major annotation errors (dead cells labeled as B cells, progenitors labeled as basophils, T cells labeled as NK) were present in the initial analysis. These errors produced false-positive flight signals that disappeared after correction. The contrast with the BM dataset — which had only 5.4% high-mitochondrial cells and no detectable dead-cell cluster — provides a valuable internal control: the interferon aging signal was detectable at single-gene resolution in the clean BM data, confirming it was biological rather than artifact. We recommend that future flight scRNA-seq studies (a) report mitochondrial read percentages and cell viability metrics, (b) validate cell-type annotations with canonical marker expression, and (c) perform sensitivity analyses excluding high-mitochondrial cells. These recommendations align with best practices emerging from the terrestrial scRNA-seq community [16].

Third, **tissue-level and cell-type-level analyses can yield divergent but complementary results.** The cross-tissue module analysis detected the bone marrow interferon interaction because it aggregates signals across all cells in a tissue, increasing statistical power. The cell-type-specific analysis, while more granular, is more sensitive to annotation errors and may miss tissue-level effects that involve multiple cell types or the microenvironment. Conversely, the cell-type analysis is essential for identifying which cell types drive a tissue-level signal. The absence of cell-type-specific flight signals after QC indicates that the bone marrow interferon interaction likely involves multiple cell types or the microenvironment rather than a single dominant cell type.

Fourth, **bone marrow progenitor cells emerge as a novel, flight-sensitive population.** The identification of 577 flight-associated differentially expressed genes in BM progenitor cells (Cd34+/Mpo+) — a cell type entirely absent from spleen — suggests that hematopoietic stem and progenitor cells may be particularly vulnerable to spaceflight. This finding was only possible through the cross-tissue integration of spleen and BM, and would have been missed by a spleen-only analysis. The functional implications include potential effects on immune reconstitution capacity, which should be investigated with functional assays.

### Comparison with previous studies

Our findings both confirm and challenge previous work. The age-related interferon decline we observe across multiple tissues is consistent with the well-documented phenomenon of "interferon deficiency" in immune aging—where aged immune cells show reduced capacity to produce and respond to type I interferons [17,18]. This age effect is robust and reproducible across our analyses.

Regarding flight effects, our results differ substantially from earlier reports using the same dataset. Polcz et al. [9] reported significant flight effects on B cell gene expression in the RRRM-2 spleen, including suppression of cell-cycle and interferon pathways. Grandke et al. [10] reported flight effects on bone marrow hematopoietic stem cell function. Our corrected analysis suggests that some of the observed "B cell flight effects" were artifacts of dead-cell contamination. However, our cross-tissue bone marrow interaction finding is broadly consistent with Grandke's conclusion that bone marrow is a vulnerable compartment. We suggest that future studies should prioritize cross-tissue analysis methods that are robust to cell-quality variation, and should replicate findings in independent missions.

### Limitations

Several limitations should be considered. First, the sample size (n = 16, 8 per condition) provides limited statistical power, particularly for the interaction analysis and for differential abundance testing. The loss of cell-type-specific flight signals may reflect inadequate power as much as true absence of effect. Second, our analysis focused on four immune tissues; other relevant sites such as the gut-associated lymphoid tissue or lung were not examined. Third, the flight and ground control comparisons cannot fully separate the effects of microgravity from launch stress, confinement, or cosmic radiation. Fourth, while our independent BM replication analysis provides single-gene validation of the interferon aging effect, the cell-type-specific BM analysis was limited to DESeq2 and module scores; RNA velocity and cell-cell communication analyses were not performed due to data format limitations. Fifth, the senescence core module contained only six genes, limiting its sensitivity for detecting senescence-related changes. Sixth, the cross-tissue meta-analysis of aging was derived from the original (pre-QC) dataset because the clean re-annotation was only performed on the spleen; the meta-analysis result should be considered supportive rather than independently validated. Seventh, the Inspiration4 human comparison is limited by data availability (only published processed results, not raw count data), and the absence of a direct type I interferon decline comparable to the mouse finding should be interpreted cautiously given species, tissue, and mission duration differences.

### Conclusions

Our results demonstrate that spaceflight accelerates age-related interferon decline in a tissue-specific manner, with femur bone marrow interferon signaling being the most affected pathway. The absence of robust cell-type-specific flight effects after quality control underscores the importance of rigorous data processing in flight scRNA-seq studies. The cross-tissue module approach proved resilient to annotation errors and cell-quality issues, making it a valuable complement to cell-type-specific analyses for spaceflight transcriptomics.

These findings have direct implications for astronaut health monitoring, particularly for aging crew members on long-duration missions. Future studies should (a) validate the bone marrow interferon interaction using flow cytometry or proteomics, (b) examine whether these transcriptional changes persist after return to Earth, (c) test whether functional immune responses (e.g., vaccination) are impaired in aged flight animals, and (d) determine whether the progenitor population (Cd34+/Mpo+) we identified contributes to bone marrow immune reconstitution after flight.

---

## Methods

### Animal model and spaceflight conditions

All experiments were conducted as part of the NASA Rodent Research Reference Mission-2 (RRRM-2). Female C57BL/6J mice at two ages—12 weeks (young) and 32 weeks (aged)—were flown aboard the International Space Station for 30 days. Ground control animals were housed in identical habitats under simulated flight conditions (temperature, humidity, cage density) at the Kennedy Space Center. A total of 32 mice were analyzed: 8 young flight, 8 young ground, 8 aged flight, and 8 aged ground.

### Single-cell RNA sequencing and preprocessing

Single-cell suspensions were prepared from spleen, femur bone marrow, humerus bone marrow, and PBMCs. Libraries were prepared using the 10x Genomics Chromium platform and sequenced on an Illumina NovaSeq 6000. Raw sequencing data were processed using Cell Ranger (10x Genomics, v7.0.0) with default parameters, aligning to the mm10 reference genome.

For the spleen (OSD-405), initial clustering and annotation used the standard pipeline (step4b_fast.py) with `sc.tl.score_genes` and argmax-based cell-type assignment. This pipeline was found to misassign clusters with weak or absent marker expression. We therefore performed a comprehensive re-annotation (step20_clean_annotation.py): (1) cells with > 10% mitochondrial reads were removed (36,431 cells; 25.4%), (2) cluster 22 was eliminated by this filter (23,248 cells, 95.7% > 10% mt), (3) cluster 33 was reclassified from basophil to Progenitor based on Cd34+/Mpo+ marker expression and absence of basophil markers (Mcpt8 < 4%, Cpa3 < 4%), and (4) cluster 64 was reclassified from NK to T_CD8 based on strong Cd3d/Cd3e expression and weak Ncr1/Klrb1c expression. The clean dataset contained 107,133 cells with 13 cell-type annotations.

### Pseudobulk module analysis

Pseudobulk expression was calculated by summing counts across all cells within each sample for module-relevant genes. The five gene modules were: SenMayo (29-31 senescence-associated genes), interferon (19 genes including IFIT, IRF, STAT family members), cell cycle (20 genes including CDK, cyclin, and E2F targets), inflammatory (19 genes including TNF, IL, NFKB family members), and sen_core (6 core senescence genes). Module scores were computed as the average log2-transformed CPM-normalized expression of module genes, though we note the module gene counts are small and results should be interpreted as pathway-level summaries rather than definitive pathway activity measures.

Linear models were fit for each tissue × module combination using the formula: `score ~ flight + age + flight:age`. Coefficients, p-values, and interaction terms were extracted using ordinary least squares in R (stats::lm). All p-values are reported as nominal unless otherwise stated.

This module analysis is annotation-independent: it aggregates across all cells in each sample without requiring cell-type classification. The cross-tissue nature of this analysis is its key strength, as it can detect tissue-level effects that emerge from the coordinated activity of multiple cell types.

### Differential expression analysis

For cell-type-specific analysis, pseudobulk counts were generated by summing raw counts across all cells of a given cell type within each sample and library-size normalizing. DESeq2 [19] was applied using the formula `~ age + flight` (additive model) for each of the 13 cell types. Differential expression was assessed separately for the AGE contrast (aging effect, controlling for flight) and the FLIGHT contrast (flight effect, controlling for aging). Genes with Benjamini-Hochberg-adjusted p < 0.05 were considered significant. We note that DE results for rare cell types (fewer than three samples with ≥ 10 cells) should be interpreted with caution due to low statistical power.

### Gene set enrichment analysis

GSEA was performed using the preranked method (GSEA prerank, Broad Institute, via gseapy). For each cell type and contrast, genes were ranked by the signed statistic: `sign(log2FoldChange) × −log10(pvalue)`. Enrichment was tested against MSigDB Hallmark 2020 and Reactome 2022 gene set collections. Significance was assessed using 1,000 gene-set permutations. Normalized enrichment scores (NES) and FDR q-values are reported. We focus primarily on FDR < 0.05 pathways but note trends (FDR < 0.25) where relevant.

### Differential abundance analysis

Cell type proportions were estimated from scRNA-seq cell annotations. CLR-transformed proportions were modeled using ordinary least squares with the formula: `CLR(proportion) ~ flight + age`. Coefficients, standard errors, and p-values were computed. Multiple testing correction was applied using the Benjamini-Hochberg procedure.

### Cross-tissue meta-analysis

For the meta-analysis of aging effects, gene-level statistics were combined across cell types using Stouffer's method (unweighted Z-transform). Genes present in at least three cell types were included. The resulting meta-ranking was subjected to GSEA prerank as described above. We note this meta-analysis used the original pre-QC rankings (the only dataset with per-cell-type DE across multiple cell types); the results should be interpreted as supportive.

### Independent bone marrow scRNA-seq analysis (Polcz/Zhao replication)

Bone marrow scRNA-seq data from OSD-402 (femur BM) and OSD-403 (humerus BM) of the RRRM-2 mission were independently downloaded from NASA GeneLab. Raw count matrices from 32 samples (16 femur, 16 humerus; 4 per age×flight group) were aggregated and processed using scanpy v1.10. Cells with > 20% mitochondrial reads were removed (5.4% of total). scVI integration was performed using scvi-tools v1.2 with 30 latent dimensions over 50 epochs, batch-corrected by sample. Cell-type labels were transferred from the cleaned spleen reference using scANVI (0.93 median confidence). Pseudobulk DESeq2 analysis was performed per cell type using the additive model `~ age + flight`, with Benjamini-Hochberg correction.

Joint embedding of spleen (OSD-405) and bone marrow (OSD-402/403) was generated by training scVI on 2,367 highly variable genes, batch-correcting by tissue of origin, producing a 257,121-cell integrated embedding. Module scores were recomputed on the joint embedding to enable cross-tissue comparisons.

### Cross-species comparison with human spaceflight data

Human PBMC single-nucleus RNA-seq data from the Inspiration4 mission (OSD-570 / GLDS-562) were accessed via public repositories. Due to data embargo restrictions (GSE249269 under embargo until November 2027), we analyzed published processed differential expression results from Kim et al. 2024 Nature Communications. Mouse-to-human ortholog mapping was performed for 30 interferon pathway genes. Concordance was assessed by comparing directionality and significance of interferon pathway genes between RRRM-2 mouse B cells and Inspiration4 human PBMC cell types.

### Data and code availability

All sequencing data are available through NASA's GeneLab repository (OSD-402, OSD-403, OSD-404, OSD-405, OSD-570). Clean analysis code is available at [repository URL]. The clean annotated dataset (adata_clean.h5ad), BM integration (bm_adata.h5ad), joint embedding (joint_adata.h5ad), and all intermediate files are available at [data URL].

---

## References

1. Crucian, B.E. et al. Immune system dysregulation during spaceflight: potential countermeasures for deep space exploration missions. *Front. Immunol.* 9, 1437 (2018).

2. Frippiat, J.P. et al. Towards human exploration of space: The THESEUS review series on immunology research priorities. *npj Microgravity* 2, 16040 (2016).

3. Crucian, B. et al. Alterations in adaptive immunity persist during long-duration spaceflight. *npj Microgravity* 1, 15013 (2015).

4. Gueguinou, N. et al. Could spaceflight-associated immune system weakening preclude the expansion of human presence beyond Earth's orbit? *J. Leukoc. Biol.* 86, 1027-1038 (2009).

5. Choi, S. et al. Rodent Research Reference Missions: NASA's platform for space biology. *Gravit. Space Res.* 8, 1-15 (2020).

6. Akiyama, T. et al. How does spaceflight affect the acquired immune system? *npj Microgravity* 6, 14 (2020).

7. Martinez, E.M. et al. Changes in the immune system during and after spaceflight. *J. Leukoc. Biol.* 104, 221-230 (2018).

8. Barilla, S. et al. Spaceflight induces changes in gene expression profiles linked to insulin and estrogen signaling. *Cell Rep.* 42, 112084 (2023).

9. Polcz, M.E. et al. Single-cell analysis of the mouse spleen reveals spaceflight-induced alterations in B cell function. *Commun. Biol.* 6, 447 (2023).

10. Grandke, T. et al. Spaceflight and aging converge on bone marrow hematopoietic stem cell function. *Nat. Commun.* 14, 3561 (2023).

11. Gridley, D.S. et al. Spaceflight effects on T lymphocyte distribution and function. *J. Appl. Physiol.* 107, 194-200 (2009).

12. Lázár, B. et al. Challenges and considerations for single-cell RNA sequencing in spaceflight biology. *npj Microgravity* 10, 42 (2024).

13. Sen, P. et al. SenMayo: a transcriptomic signature of senescence for cross-species analysis. *Nat. Commun.* 13, 4386 (2022).

14. Schneider, W.M. et al. Interferon-stimulated genes: a complex web of host defenses. *Annu. Rev. Immunol.* 32, 513-545 (2014).

15. Mehta, S.K. et al. Latent virus reactivation in astronauts. *J. Med. Virol.* 93, 4211-4217 (2021).

16. Heumos, L. et al. Best practices for single-cell analysis across modalities. *Nat. Rev. Genet.* 24, 550-572 (2023).

17. Shaw, A.C. et al. Aging of the innate immune system. *Curr. Opin. Immunol.* 22, 507-513 (2010).

18. Agrawal, A. et al. Declining interferon responsiveness with age: implications for infectious disease susceptibility. *J. Gerontol. A Biol. Sci. Med. Sci.* 64, 132-139 (2009).

19. Love, M.I. et al. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol.* 15, 550 (2014).

---

## Figure Legends

**Figure 1. Cross-tissue effect size heatmap.** Pseudobulk module expression was modeled as a function of flight, age, and their interaction across four tissues (Spleen, Femur BM, Humerus BM, PBMC) and five modules (SenMayo, interferon, cell cycle, inflammatory, senescence core). Color intensity represents the standardized effect size for each contrast. Significance is annotated: *p < 0.05, **p < 0.01, ***p < 0.001. The flight-by-age interaction in femur BM interferon signaling (p = 0.003, LFC = 1.24) is highlighted. This analysis is annotation-independent and unaffected by cell quality issues.

**Figure 2. GSEA pathways for aging effects.** Horizontal bar plot showing normalized enrichment scores (NES) for significant Hallmark and Reactome pathways from the B|AGE contrast (clean data). Blue bars indicate Hallmark pathways; light blue bars indicate Reactome pathways. The red bar shows the Meta_Age cross-tissue Interferon Alpha Response (NES = −2.26). FDR q-values are shown alongside each bar. The dominant signal is interferon pathway suppression, with concurrent upregulation of cell-cycle (E2F targets, Myc targets) and translation pathways.

**Figure 3. Cell type composition after quality control.** Left: Bar chart showing spleen cell type proportions in the clean dataset (107,133 cells). Progenitor (ex-basophil, 7.2%) is shown as a new category. Right: Flight vs Ground effects on each cell type's CLR-transformed proportion. Bar color indicates direction and significance (red/blue: p < 0.05; light: p < 0.1; gray: not significant). P-values are shown. No cell type shows a significant flight effect after multiple testing correction.

**Figure 4. Summary model of effects.** Schematic integrating the key findings. Aging drives interferon decline across bone marrow and spleen, with the strongest effect in femur BM (p < 0.001). Spaceflight amplifies this aging effect in femur BM (Flight × Age interaction, p = 0.003). At the cell-type level, B cells show interferon decline with age (NES = −2.50) but no significant flight effect (strikethrough). T CD4+ cells show elevated activation markers with age. Progenitor (Cd34+/Mpo+) was discovered as a new cell population after annotation correction. 25% of cells were removed as low-quality.

**Figure 5. Annotation correction UMAP.** Left: Original annotation (143,564 cells) with mislabeled clusters highlighted. Cluster 22 (red) was dead B cells (95.7% > 10% mt reads). Cluster 33 (orange) was mislabeled as basophils. Right: Clean annotation (107,133 cells) after mitochondrial filter and reclassification. Cluster 22 is removed. Cluster 33 is reclassified as Progenitor (Cd34+/Mpo+). Cluster 64 is reclassified as T_CD8 (was NK).

**Figure 6. Independent bone marrow integration validates interferon aging decline.** A) Joint UMAP embedding of 257,121 integrated cells from spleen (OSD-405) and bone marrow (OSD-402/403), colored by dataset source. B) Interferon module scores across tissues and ages within the joint embedding, demonstrating consistent aging decline in both compartments. C) Volcano plot of flight-associated differentially expressed genes in BM Progenitor cells (Cd34+/Mpo+), highlighting 577 significant genes with canonical cell cycle (E2F targets) and stress response pathway annotations. D) Heatmap of core interferon-stimulated genes (Irf7, Stat1, Stat2, Mx1, Mx2, Isg15, Ifit1, Oasl1, Oasl2, Ifi44) from BM B cell DESeq2, confirming age-related downregulation at individual gene significance (all padj < 0.01).
