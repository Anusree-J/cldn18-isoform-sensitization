# Isoform-Selective Pharmacological Induction of CLDN18.2 in Pancreatic and Gastric Cancer

[![Preprint DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24772342.svg)](https://doi.org/10.5281/zenodo.24772342)
[![Code DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24771650.svg)](https://doi.org/10.5281/zenodo.24771650)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Cross-modal cis-regulatory mapping, single-cell perturbation analysis, foundation-model benchmarking, and purity-controlled TCGA multi-omics investigating lung-sparing pharmacological sensitization of *CLDN18.2* in *CLDN18*-low pancreatic and gastric adenocarcinomas.

*Preclinical computational research only. Experimental isoform-specific RT-qPCR and live-cell zolbetuximab flow cytometry are required before any translational application.*

---

## Overview

![Figure 1 — Overview and cross-modal evidence matrix](results/fig1_overview_and_matrix.png)

*CLDN18.2* (ENST00000343735 / NM_001002026.3) is a validated immunotherapy target in gastric and pancreatic cancer (zolbetuximab FDA-approved 2024 following SPOTLIGHT and GLOW; 101 active trials on ClinicalTrials.gov), yet ~60–70% of patients are excluded for sub-threshold tumor expression. Pharmacological upregulation of *CLDN18.2* must spare its alternative first-exon isoform *CLDN18.1* (ENST00000183605 / NM_016369.4), which is constitutively expressed in healthy lung alveolar epithelium (GTEx v10: 151.0 TPM) from a promoter 11.43 kb downstream (`chr3:138,010,165` vs. `chr3:137,998,735`, GRCh38).

Integrating **AlphaGenome** (1 Mb multi-tissue tracks + 7,368-SNV mutagenesis), **Tahoe-100M** (64,066 pseudobulk DESeq2 records; 5,338 *CLDN18* drug tests), **CellGemma** (`google/cellgemma-e4b`; 1,436 A100-40GB generations), and **1,099 primary human TCGA tumors** (PAAD *n* = 177, STAD *n* = 412, LUAD *n* = 510), this repository reports four main findings:

1. **Poised-promoter, dormant-enhancer state in pancreas (AlphaGenome, Figure 2):** Pancreas/Panc1 poises the upstream *CLDN18.2* promoter (CAGE = 7.56, DNASE = 0.28) while keeping lung *CLDN18.1* silent (RNA = 0.08), yet productive *CLDN18* RNA stays 11.8-fold below stomach because two stomach-specific distal enhancers (E-10.5kb and E+21kb) remain inactive. Mutagenesis resolves a shared *FOXA1/2* + *GATA4/6* + *HNF1* + *KLF5* + *AP-1* motif grammar across all three *CLDN18.2* elements.
2. **Five lung-sparing repurposable drug axes (Tahoe-100M, Figures 3–4):** Unbiased MOA enrichment identifies mTOR (*p* = 0.0019), proteasome (*p* = 0.0048), microtubule (*p* = 0.0216), and PI3K/AKT (*p* = 0.0127) inhibitors, alongside ROCK (Hydroxyfasudil *padj* = 7.79×10⁻²⁵; FDA oral Belumosudil cross-line in KATO III and PANC-1), HIF-2α (Belzutifan cross-line in KATO III and PANC-1), and translation (4EGI-1, Harringtonine) inhibitors—all with zero prior *CLDN18.2* clinical trials—while recovering the published benchmark irinotecan (PMID: 42133042). Across 1,290 KATO III tests, *CLDN18* induction correlates with *FOXA2* (*p* = 2.53×10⁻¹²), *HNF1B* (*p* = 2.32×10⁻¹¹), *JUN* (*p* = 8.51×10⁻¹⁰), *GATA6* (*p* = 3.43×10⁻⁴), and *KLF5* (*p* = 2.68×10⁻³).
3. **Isoform-resolved human tumor specificity & external proteomic validation (TCGA + UCSC Xena TOIL + CPTAC-PDAC, Figures 5–6):**
   - **UCSC Xena TOIL (*n* = 1,094 TCGA tumors):** 99.56% (PAAD) and 99.44% (STAD) of expressed *CLDN18* transcripts are *CLDN18.2* (Exon 1b), whereas LUAD flips to 99.38% *CLDN18.1* (Exon 1a). After epithelial-purity adjustment (*EPCAM/KRT8/KRT18/KRT19*), our *GI-4* TF score predicts isoform-specific *CLDN18.2* in PAAD (*ρ* = +0.484, *p* = 8.4×10⁻¹²) and STAD (*ρ* = +0.487, *p* = 8.9×10⁻²⁶), gastric *ROCK2* anti-correlates with *CLDN18.2* (*ρ* = -0.166, *p* = 7.6×10⁻⁴), lung *NKX2-1* correlates exclusively with *CLDN18.1* (*p* = 7.3×10⁻⁵; *CLDN18.2* *p* = 0.64), and lung *EPAS1* correlates specifically with *CLDN18.1* (*ρ* = +0.321, *p* = 1.2×10⁻¹³). Roughly **24.9% of PAAD** and **28.2% of STAD** patients are *CLDN18*-low yet GI-TF-poised.
   - **Independent external CPTAC-PDAC cohort (*n* = 140, *Cell* 2021):** *CLDN18* mRNA strongly predicts mass-spec CLDN18 protein (purity-adjusted *ρ* = +0.873, *p* = 6.6×10⁻⁴⁵), *GI-4* predicts CLDN18 protein (*ρ* = +0.546, *p* = 3.0×10⁻¹²), EPIC methylation replicates against protein (*ρ* = -0.428, *p* = 8.7×10⁻⁶), and *MTOR* remains negatively correlated after purity adjustment (*ρ* = -0.233, *p* = 5.6×10⁻³).
4. **CellGemma (`google/cellgemma-e4b`) benchmark (Figure 7):** Direct *CLDN18* prediction yields 0/600 hits (ROC-AUC = 0.500) because *CLDN18* ranks `#6,457` out of 19,593 genes even in KATO III, outside CellGemma's top-1,000 `Source:` input cutoff. However, global predicted `top15_up` signatures recover exact wet-lab mechanism twins zero-shot for three unseen FDA analogs: Omacetaxine–Harringtonine (rank 1/59, 100th pct), Inavolisib–Alpelisib (4/59, 94.8th pct), and Netarsudil–Hydroxyfasudil (5/59, 93.1st pct).

---

## Preprint & Protocol

- **Published Preprint (Zenodo DOI):** [10.5281/zenodo.24772342](https://doi.org/10.5281/zenodo.24772342) · [`manuscript/preprint.pdf`](manuscript/preprint.pdf)
- **Archived Code Release (Zenodo DOI):** [10.5281/zenodo.24771650](https://doi.org/10.5281/zenodo.24771650)
- **LaTeX & Markdown Source:** [`manuscript/preprint.tex`](manuscript/preprint.tex) · [`manuscript/preprint.md`](manuscript/preprint.md)
- **Two-Week Bench Validation Protocol:** [`docs/wetlab_validation_protocol.md`](docs/wetlab_validation_protocol.md)

---

## Citation

```bibtex
@misc{jayakrishnan2026cldn18,
  author       = {Jayakrishnan, Anusree},
  title        = {Isoform-Selective Pharmacological Induction of CLDN18.2 in Pancreatic and Gastric Cancer via Cis-Regulatory, Single-Cell, and Human Tumor Modeling},
  year         = {2026},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.24772342},
  url          = {https://doi.org/10.5281/zenodo.24772342}
}
```

---

## Limitations

1. **Isoform resolution:** 3'-end scRNA-seq (Tahoe-100M) and bulk RSEM (TCGA) quantify gene-level *CLDN18*; Exon 1b vs. Exon 1a RT-qPCR is required to verify *CLDN18.2* specificity.
2. **Surface display:** mRNA upregulation does not guarantee plasma-membrane ECL1 display or ADCC sensitivity; live-cell zolbetuximab flow cytometry and PBMC ADCC assays are required.
3. **Normal alveolar safety:** A549 is a lung adenocarcinoma line; confirmatory counter-screening in primary human alveolar epithelial cells is required.
4. **TCGA-PAAD purity:** Bulk PAAD *EPAS1* and *MTOR* correlations attenuate after epithelial-purity adjustment (Table 3 in preprint), whereas pure cell-line perturbations confirm cell-autonomous induction.
5. **DNA methylation gate:** 81.7%–84.1% of poised *CLDN18*-low TCGA tumors carry promoter methylation (*β* ≥ 0.85), motivating parallel testing with a low-dose hypomethylating pre-pulse.

---

## Reproduction

Requires Python ≥ 3.11 and [`uv`](https://docs.astral.sh/uv/).

```bash
uv sync

# 1. AlphaGenome tracks and saturation mutagenesis (requires ALPHAGENOME_API_KEY in ~/.env)
uv run python scripts/01_alphagenome_cldn18_switches.py

# 2. Tahoe-100M single-cell perturbation audit
uv run python scripts/05_tahoe_wetlab_fast.py
uv run python scripts/06_synthesize_and_redteam.py

# 3. Poised-baseline CellGemma benchmark on Modal (requires `modal setup`)
uv run python scripts/08a_build_poised_drug_panel.py
uv run modal run scripts/08b_modal_cellgemma_poised_screen.py
uv run python scripts/08c_analyze_poised_cellgemma.py

# 4. TCGA-PAAD / TCGA-STAD / TCGA-LUAD, CPTAC-PDAC proteomics & UCSC Xena isoform validation
uv run python scripts/09_tcga_patient_validation.py
uv run python scripts/12_external_cptac_validation.py
uv run python scripts/13_xena_isoform_and_tahoe_audit.py

# 5. Regenerate all seven 300-DPI figures and typeset A4 preprint (requires pandoc + Chrome)
uv run python scripts/10_generate_publication_figures.py
uv run python scripts/11_build_preprint_pdf_tex.py
```

---

## License & Data Attribution

Code in this repository is licensed under the [MIT License](LICENSE). Primary datasets and models remain governed by their respective licenses: AlphaGenome (Google DeepMind), CellGemma `google/cellgemma-e4b` (Apache 2.0), Tahoe-100M (CC0-1.0), TCGA PanCancer Atlas / Firehose Legacy via cBioPortal, Ensembl GRCh38, GTEx v10, ChEMBL, ClinicalTrials.gov, and NCBI PubMed.
