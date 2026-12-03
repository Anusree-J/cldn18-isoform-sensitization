# Preclinical Wet-Lab Validation Protocol: Isoform-Selective `CLDN18.2` Priming

## Objective
Test whether prioritized FDA-approved small molecules selectively induce `CLDN18.2` (Exon 1b) mRNA and plasma-membrane zolbetuximab binding in `CLDN18`-low pancreatic and gastric cancer cell lines without inducing `CLDN18.1` (Exon 1a) in lung epithelial controls.

---

## 1. Cell Line Panel

| Cell Line | Lineage | Baseline `CLDN18` State | Role |
|---|---|---|---|
| `PANC-1` | Pancreatic ductal adenocarcinoma | Low / poised | Primary PDAC sensitization model |
| `Hs 766T` | Pancreatic ductal adenocarcinoma | Low / poised | Secondary PDAC sensitization model |
| `KATO III` | Gastric adenocarcinoma | Intermediate / poised | Primary gastric model (Tahoe benchmark) |
| `SNU-1` | Gastric adenocarcinoma | Very low | Low-baseline gastric stringency test |
| `A549` (plus primary human alveolar epithelial cells for confirmatory hits) | Lung epithelium | `CLDN18.1` control | Off-target lung safety counter-screen |

---

## 2. Compound Panel and Dosing (24 h and 48 h Sub-Cytotoxic Pulse)

| Pathway Axis | Compound | Working Concentrations | Rationale |
|---|---|---|---|
| HIF-2α (`EPAS1`) | `Belzutifan` | `0.5 µM`, `2.0 µM` | Cross-line `KATO III` + `PANC-1` hit; `EPAS1` elevated in poised `PAAD` (`p = 3.4e-4`) and opposite-sign in lung `LUAD` (`p = 1.4e-3`) |
| ROCK1/2 | `Belumosudil` / `Hydroxyfasudil` | `0.5 µM`, `2.0 µM` (`5.0 µM` for Hydroxyfasudil) | Strongest `KATO III` hit (`padj = 7.8e-25`); two-scaffold confirmation in `KATO III` + `PANC-1`; `ROCK2` elevated in poised `STAD` (`p = 3.9e-3`) |
| PI3K / AKT / mTOR | `Alpelisib` (`Inavolisib`), `Capivasertib` (`Ipatasertib`), `Temsirolimus` | `0.5 / 2.0 µM` (PI3Kα); `0.25 / 0.5 µM` (AKT); `0.1 / 1.0 µM` (mTOR) | Enriched class (`mTOR p = 0.0019`, `PI3K/AKT p = 0.0127`); `MTOR` elevated in poised `PAAD` (`p = 2.6e-3`) |
| Proteasome (`PSMB5`) | `Bortezomib` / `Ixazomib` | `5 nM`, `25 nM` (Bortezomib); `50 nM`, `250 nM` (Ixazomib) | Enriched class (`p = 0.0048`); replicated across 2 gastric lines × 3 doses |
| Translation | `Omacetaxine Mepesuccinate` | `10 nM`, `50 nM` (strictly sub-micromolar) | Zero-shot CellGemma twin (`#1/59`) of wet-lab `Harringtonine` (`Hs 766T` + `KATO III`); avoid `≥1 µM` translational shutdown |
| Epigenetic co-priming arm *(optional)* | `Azacitidine` or `Decitabine` | `100 nM` 48 h pre-pulse prior to lead drugs | Tests whether demethylating `CLDN18` (`β ≥ 0.85` in ~82% of poised TCGA tumors) amplifies induction |
| Controls | DMSO (0.1%) / `Irinotecan` (`0.5 µM`) | Vehicle / single active dose | Negative vehicle control and literature positive benchmark (Takiguchi et al., *J Gastroenterol* 2026) |

---

## 3. Two-Stage Assay Readouts and Go/No-Go Criteria

### Stage 1 (Days 1–5): Isoform-Specific RT-qPCR
- **Primer design:** Anchor forward primers uniquely in **Exon 1b** (`CLDN18.2`, `chr3:137,998,735–137,999,088`, GRCh38) vs. **Exon 1a** (`CLDN18.1`, `chr3:138,010,165–138,010,445`), paired with a shared reverse primer in Exon 2 (`chr3:138,023,658+`).
- **Secondary pharmacodynamic panel:** `FOXA2`, `HNF1B`, `GATA6`, `GATA4`, `KLF5`, and housekeeping controls (`GAPDH`, `RPLP0`).
- **Viability check:** CellTiter-Glo or trypan blue viability ≥75% at harvest to rule out non-specific cytotoxicity artifacts.
- **Pass criterion:** ≥2.0-fold induction of `CLDN18.2` (`p < 0.05`, n = 3 biological replicates) in ≥1 tumor line AND <1.3-fold change in `CLDN18.1` in lung `A549`.

### Stage 2 (Days 6–14): Surface Display and Functional Sensitization
- **Live-cell flow cytometry:** Stain non-permeabilized drug-treated vs. DMSO-treated cells with clinical-grade anti-CLDN18.2 antibody (**zolbetuximab / IMAB362**) + isotype control to quantify ΔMFI and % CLDN18.2-positive cells.
- **Functional killing:** Co-culture drug-primed tumor cells with healthy-donor human PBMCs (E:T = 10:1 and 20:1) ± zolbetuximab (`1–10 µg/mL`) and measure specific lysis (LDH release or calcein-AM) to test whether target upregulation converts resistant lines into ADCC responders.
- **Confirmatory lung safety:** Re-test Stage 2 winners for `CLDN18.1` mRNA and protein in primary human alveolar epithelial cells.
