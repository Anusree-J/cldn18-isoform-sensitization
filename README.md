# Isoform-Selective Pharmacological Induction of `CLDN18.2` in Pancreatic and Gastric Cancer

Computational cis-regulatory mapping, single-cell perturbation analysis, foundation-model benchmarking, and multi-omic TCGA validation investigating lung-sparing pharmacological sensitization of `CLDN18.2` in `CLDN18`-low pancreatic and gastric adenocarcinomas.

*Preclinical computational research only. Experimental isoform-specific RT-qPCR and surface flow-cytometry validation are required before any translational application.*

---

## Summary

`CLDN18.2` (`ENST00000343735` / `NM_001002026.3`) is a validated immunotherapy target in gastric and pancreatic cancer (zolbetuximab FDA-approved 2024; 101 active trials on ClinicalTrials.gov), but ~60–70% of patients are excluded for low tumor expression. Pharmacological upregulation of `CLDN18.2` must spare its alternative first-exon isoform `CLDN18.1` (`ENST00000183605` / `NM_016369.4`), which is constitutively expressed in healthy lung alveolar epithelium (GTEx v10: 151.0 TPM) from a promoter 11.43 kb downstream (`chr3:138,010,165` vs. `chr3:137,998,735`, GRCh38).

Integrating **AlphaGenome**, **Tahoe-100M** (64,066 pseudobulk DESeq2 records; 5,338 `CLDN18` drug tests), **CellGemma** (`google/cellgemma-e4b`; 1,436 A100-40GB generations), and **1,099 primary human TCGA tumors** (`PAAD` n = 177, `STAD` n = 412, `LUAD` n = 510), this repository reports four findings:

1. **Poised-promoter, dormant-enhancer state in pancreas (AlphaGenome):** Pancreas/`Panc1` poises the upstream `CLDN18.2` promoter (`CAGE = 7.56`, `DNASE = 0.28`) while keeping lung `CLDN18.1` silent (`RNA = 0.08`), but `CLDN18` RNA remains 11.8-fold below stomach because two stomach-specific distal enhancers (`E-10.5kb`, `E+21kb`) remain inactive. Saturation mutagenesis (7,368 SNVs) resolves a shared `FOXA1/2 + GATA4/6 + HNF1 + KLF5 + AP-1` motif grammar across all three `CLDN18.2` elements.
2. **Five lung-sparing repurposable drug axes (Tahoe-100M):** Unbiased MOA enrichment identifies mTOR (p = 0.0019), proteasome (p = 0.0048), microtubule (p = 0.0216), and PI3K/AKT (p = 0.0127) inhibitors, plus ROCK (`Hydroxyfasudil` padj = 7.79×10⁻²⁵; `Belumosudil` cross-line in `KATO III` + `PANC-1`), HIF-2α (`Belzutifan` cross-line in `KATO III` + `PANC-1`), and translation (`4EGI-1`, `Harringtonine`) inhibitors—all with zero prior `CLDN18.2` clinical trials—while recovering the published benchmark `Irinotecan` (PMID: 42133042). Wet-lab `CLDN18` induction correlates across 1,290 `KATO III` perturbations with `FOXA2` (p = 2.53×10⁻¹²), `HNF1B` (p = 2.32×10⁻¹¹), `JUN` (p = 8.51×10⁻¹⁰), `GATA6` (p = 3.43×10⁻⁴), and `KLF5` (p = 2.68×10⁻³).
3. **Human tumor biomarker and opposite-sign lung protection (TCGA, n = 1,099):** A four-TF GI score (`GATA4+GATA6+HNF1B+FOXA2`) predicts `CLDN18` in `PAAD` (ρ = +0.607, p = 3.55×10⁻¹⁹) and `STAD` (ρ = +0.485, p = 1.21×10⁻²⁵), while lung `NKX2-1` correlates exclusively in `LUAD` (FDR = 1.77×10⁻³). Roughly **24.9% of `PAAD`** and **28.2% of `STAD`** patients are `CLDN18`-low yet GI-TF-poised, with elevated organ-matched drug targets: `EPAS1` (HIF-2α, p = 3.42×10⁻⁴) and `MTOR` (p = 2.56×10⁻³) in poised `PAAD`—with `EPAS1` reversing sign in lung `LUAD` (p = 1.38×10⁻³; overall ρ = +0.256, FDR = 1.98×10⁻⁸)—and `ROCK2` (p = 3.89×10⁻³) in poised `STAD`. Promoter DNA methylation (`PAAD` ρ = -0.706; `STAD` ρ = -0.645) forms a secondary epigenetic gate.
4. **CellGemma (`google/cellgemma-e4b`) calibration audit:** Direct `CLDN18` prediction fails (`0/600` hits; ROC-AUC = 0.500) because `CLDN18` ranks `#6,457` out of 19,593 genes even in `KATO III`, outside CellGemma's top-1,000 `Source:` input cutoff. However, global predicted `top15_up` signatures recover exact mechanism twins zero-shot for three unseen FDA analogs (`Omacetaxine–Harringtonine` #1/59, `Inavolisib–Alpelisib` #4/59, `Netarsudil–Hydroxyfasudil` #5/59).

| AlphaGenome Cis-Regulatory Architecture | Real Human TCGA Validation (n = 1,099) |
|---|---|
| ![Figure 1](results/fig1_alphagenome_cldn18_switches.png) | ![Figure 4](results/fig4_tcga_patient_validation.png) |

---

## Preprint & Protocol

- **Manuscript (PDF):** [`manuscript/preprint.pdf`](manuscript/preprint.pdf)
- **Manuscript (LaTeX & Markdown):** [`manuscript/preprint.tex`](manuscript/preprint.tex) · [`manuscript/preprint.md`](manuscript/preprint.md)
- **Bench Validation Protocol:** [`docs/wetlab_validation_protocol.md`](docs/wetlab_validation_protocol.md)

---

## Key Limitations

1. **Isoform resolution:** 3'-end scRNA-seq (Tahoe-100M) and bulk RSEM (TCGA) quantify gene-level `CLDN18`; exon-specific RT-qPCR (Exon 1b vs. Exon 1a) is required to verify `CLDN18.2` specificity.
2. **Surface protein display:** mRNA upregulation does not guarantee membrane-folded ECL1 epitope display or ADCC sensitivity; live-cell zolbetuximab flow cytometry and PBMC ADCC assays are required.
3. **Lung safety model:** `A549` is a lung adenocarcinoma line; counter-screening in primary human alveolar epithelial cells is required.
4. **Promoter DNA methylation:** 81.7%–84.1% of poised `CLDN18`-low TCGA tumors carry promoter methylation (`β ≥ 0.85`), motivating wet-lab testing with and without low-dose hypomethylating priming.

---

## Repository Structure

```text
.
├── manuscript/
│   ├── preprint.md                        # Full IMRaD manuscript source
│   ├── preprint.tex                       # Standalone LaTeX (bioRxiv/Overleaf)
│   └── preprint.pdf                       # Typeset PDF with Figures 1–5
├── docs/
│   └── wetlab_validation_protocol.md      # Two-week RT-qPCR & zolbetuximab assay plan
├── scripts/
│   ├── 01_alphagenome_cldn18_switches.py  # AlphaGenome 1 Mb tracks & AVI mutagenesis
│   ├── 02_build_fda_drug_library.py       # 172 FDA drug library (Tahoe + ChEMBL)
│   ├── 04_modal_cellgemma_screen.py       # Run 1 CellGemma zero-baseline A100 screen
│   ├── 05_tahoe_wetlab_fast.py            # Tahoe-100M DESeq2 extraction (88 shards)
│   ├── 06_synthesize_and_redteam.py       # MOA enrichment, TF correlation & filtering
│   ├── 07_generate_publication_figures.py # Figures 1–3
│   ├── 08a_build_poised_drug_panel.py     # 60-drug calibrated & unseen analog panel
│   ├── 08b_modal_cellgemma_poised_screen.py # Run 2 CellGemma poised-baseline A100 screen
│   ├── 08c_analyze_poised_cellgemma.py    # ROC-AUC calibration & zero-shot twin analysis
│   ├── 09_tcga_patient_validation.py      # 1,099-patient TCGA-PAAD/STAD/LUAD analysis
│   ├── 10_generate_tcga_and_cellgemma_figures.py # Figures 4–5
│   └── 11_build_preprint_pdf_tex.py       # Build manuscript/preprint.{tex,pdf}
├── data/                                  # Curated panels, sequences & TCGA parquet
├── results/                               # All summary tables and Figures 1–5
├── pyproject.toml                         # Python >=3.11 dependencies (uv)
└── LICENSE                                # MIT License
```

---

## Reproduction

Requires Python ≥ 3.11 and [`uv`](https://docs.astral.sh/uv/).

```bash
uv sync

# 1. AlphaGenome tracks and saturation mutagenesis (requires ALPHAGENOME_API_KEY in ~/.env)
uv run python scripts/01_alphagenome_cldn18_switches.py

# 2. Tahoe-100M single-cell perturbation audit and Figures 1–3
uv run python scripts/05_tahoe_wetlab_fast.py
uv run python scripts/06_synthesize_and_redteam.py
uv run python scripts/07_generate_publication_figures.py

# 3. Poised-baseline CellGemma benchmark on Modal (requires `modal setup`)
uv run python scripts/08a_build_poised_drug_panel.py
uv run modal run scripts/08b_modal_cellgemma_poised_screen.py
uv run python scripts/08c_analyze_poised_cellgemma.py

# 4. TCGA-PAAD / TCGA-STAD / TCGA-LUAD validation and Figures 4–5
uv run python scripts/09_tcga_patient_validation.py
uv run python scripts/10_generate_tcga_and_cellgemma_figures.py

# 5. Rebuild LaTeX and PDF preprint (requires pandoc + Chromium/Chrome)
uv run python scripts/11_build_preprint_pdf_tex.py
```

---

## Data Attribution & License

Code in this repository is licensed under the [MIT License](LICENSE). Primary datasets and models remain governed by their respective licenses and terms: AlphaGenome (Google DeepMind), CellGemma `google/cellgemma-e4b` (Apache 2.0), Tahoe-100M (CC0-1.0), TCGA PanCancer Atlas / Firehose Legacy via cBioPortal, Ensembl GRCh38, GTEx v10, ChEMBL, ClinicalTrials.gov, and NCBI PubMed.
