# Cross-Modal Cis-Regulatory, Single-Cell Perturbation, and Human Tumor Analysis of Isoform-Selective `CLDN18.2` Induction in Pancreatic and Gastric Cancer

**Anusree Jayakrishnan**  
*Independent Researcher*  
*Preprint draft (preclinical computational research; not for clinical use)*

---

## Abstract

**Background:** Claudin-18 isoform 2 (`CLDN18.2`, `ENST00000343735` / `NM_001002026.3`) is a clinically validated cell-surface target in gastric/gastroesophageal junction and pancreatic adenocarcinomas, with zolbetuximab approved in 2024 following the Phase 3 SPOTLIGHT and GLOW trials [1, 2]. However, roughly 60–70% of patients are excluded from `CLDN18.2`-directed therapies due to sub-threshold tumor expression. Pharmacological upregulation of `CLDN18.2` requires sparing its alternative first-exon isoform, `CLDN18.1` (`ENST00000183605` / `NM_016369.4`), which is constitutively expressed in healthy lung alveolar epithelium (GTEx v10: 151.0 TPM) from a separate promoter 11.43 kb downstream (`chr3:138,010,165` vs. `chr3:137,998,735`, GRCh38) [3, 4].

**Methods:** We integrated four public computational and experimental resources: (i) AlphaGenome 1 Mb multi-tissue regulatory prediction across stomach, lung, and pancreas (`Panc1`), paired with 7,368-variant in silico saturation mutagenesis [5]; (ii) an audit of 64,066 single-cell pseudobulk DESeq2 differential expression records (5,338 `CLDN18` drug–dose–cell tests) from Tahoe-100M across gastric (`KATO III`, `SNU-1`), pancreatic (`Hs 766T`, `Panc 03.27`, `PANC-1`), and lung (`A549`) lines [6]; (iii) a controlled 1,436-generation benchmark of the perturbation model CellGemma (`google/cellgemma-e4b`) across zero-baseline and poised tumor cell lines [7]; and (iv) multi-omic analysis of 1,099 human primary tumors from TCGA (`PAAD` n = 177, `STAD` n = 412, `LUAD` n = 510) covering RSEM mRNA, HM450 DNA methylation, RPPA proteomics, molecular subtypes, and somatic mutations [8–10].

**Results:** AlphaGenome predicts a poised-promoter, dormant-enhancer regulatory state in pancreas: the upstream `CLDN18.2` promoter shows open chromatin and initiation signal (`CAGE = 7.56`, `DNASE = 0.28`) while the downstream `CLDN18.1` promoter remains silent (`RNA = 0.08`), yet `CLDN18` RNA remains 11.8-fold lower than in stomach (`0.29` vs. `3.40`) because two stomach-specific distal enhancers (`E-10.5kb`, `chr3:137,988,000–137,988,500`; `E+21kb`, `chr3:138,019,500–138,020,500`) remain inactive. Saturation mutagenesis resolves a shared `FOXA1/2 + GATA4/6 + HNF1 + KLF5 + AP-1` motif grammar across all three `CLDN18.2` cis-elements. This regulatory code validates dynamically in Tahoe-100M (`KATO III`, n = 1,290 perturbations: `FOXA2` p = 2.53×10⁻¹², `HNF1B` p = 2.32×10⁻¹¹, `JUN` p = 8.51×10⁻¹⁰, `GATA6` p = 3.43×10⁻⁴, `KLF5` p = 2.68×10⁻³) and clinically in TCGA (four-factor GI score `GATA4+GATA6+HNF1B+FOXA2`: `PAAD` ρ = +0.607, p = 3.55×10⁻¹⁹; `STAD` ρ = +0.485, p = 1.21×10⁻²⁵), whereas the lung regulator `NKX2-1` correlates with `CLDN18` exclusively in `LUAD` (FDR = 1.77×10⁻³; `PAAD`/`STAD` FDR > 0.59). Unbiased mechanism-of-action enrichment in Tahoe-100M identifies five lung-sparing repurposable classes—mTOR/PI3K/AKT inhibitors (`mTOR` Fisher p = 0.0019; `PI3K/AKT` MWU p = 0.0127), proteasome inhibitors (p = 0.0048), ROCK inhibitors (`Hydroxyfasudil` padj = 7.79×10⁻²⁵; `Belumosudil` cross-line in `KATO III` and `PANC-1`), HIF-2α inhibition (`Belzutifan` cross-line in `KATO III` and `PANC-1`), and translation inhibitors (`4EGI-1`, `Harringtonine`)—while recovering the published benchmark `Irinotecan` [11]. In TCGA, 24.9% of `PAAD` and 28.2% of `STAD` patients (38.3%–43.3% of currently ineligible patients) comprise a `CLDN18`-low, GI-TF-poised subgroup characterized by elevated organ-matched drug targets: `EPAS1` (HIF-2α; Cohen's d = +0.51, p = 3.42×10⁻⁴) and `MTOR` (d = +0.57, p = 2.56×10⁻³) in poised `PAAD`—with `EPAS1` reversing sign in lung `LUAD` (d = -0.38, p = 1.38×10⁻³; overall ρ = +0.256, FDR = 1.98×10⁻⁸)—and `ROCK2` (d = +0.43, p = 3.89×10⁻³) in poised `STAD`. Promoter DNA methylation strongly anti-correlates with `CLDN18` expression (`PAAD` ρ = -0.706, `STAD` ρ = -0.645), defining a secondary epigenetic gate. Finally, controlled evaluation of CellGemma exposes an input-truncation blind spot for low-abundance targets (`CLDN18` ranks #6,457 even in `KATO III`, below CellGemma's top-1,000 input window; direct `CLDN18` ROC-AUC = 0.500), while demonstrating zero-shot transcriptome twin recovery for unseen FDA analogs (`Omacetaxine–Harringtonine` rank 1/59, `Inavolisib–Alpelisib` 4/59, `Netarsudil–Hydroxyfasudil` 5/59).

**Conclusions:** These analyses define a candidate patient-selection signature (`GATA4/GATA6/HNF1B/FOXA2` plus `CLDN18` methylation), prioritize five FDA-approved lung-sparing sensitization axes supported by both single-cell perturbation and human tumor target expression, and specify a two-week isoform-specific RT-qPCR and zolbetuximab flow-cytometry validation protocol.

**Keywords:** CLDN18.2, pancreatic ductal adenocarcinoma, gastric adenocarcinoma, cis-regulatory genomics, drug repurposing, AlphaGenome, Tahoe-100M, CellGemma, TCGA.

---

## 1. Introduction

Claudin-18 (`CLDN18`, `ENSG00000066405`, chromosome 3q22.3) encodes a tight-junction membrane protein with strictly bimodal expression across healthy human tissues in GTEx v10: stomach (427.67 TPM), lung (150.96 TPM), testis (2.36 TPM), and <1.0 TPM across the remaining 51 normal tissues [4]. Tissue specificity is governed by two alternative promoters separated by 11,430 bp that transcribe mutually exclusive first exons spliced onto identical Exons 2–5 (`chr3:138,023,658–138,033,649`, amino acids 70–261) [3]:

- **`CLDN18.2`** (`ENST00000343735`, `NM_001002026.3`, Exon 1b TSS `chr3:137,998,735`, N-terminus `MAVTACQGLG`): restricted to differentiated gastric mucosal epithelium in normal physiology and ectopically expressed in gastric/gastroesophageal junction (GEJ) and pancreatic ductal adenocarcinomas (PDAC).
- **`CLDN18.1`** (`ENST00000183605`, `NM_016369.4`, MANE Select, Exon 1a TSS `chr3:138,010,165`, N-terminus `MSTTTCQVVA`): restricted to pulmonary alveolar epithelium, where it maintains alveolar barrier function.

Because the extracellular loop 1 (ECL1) epitope bound by zolbetuximab and related antibodies resides within Exon 1b, clinical eligibility in Phase 3 trials (SPOTLIGHT and GLOW) and over 100 active clinical trials (60 gastric, 41 pancreatic on ClinicalTrials.gov) is restricted to tumors with high `CLDN18.2` membrane positivity (approximately 30–38% of screened patients) [1, 2]. Pharmacologically elevating `CLDN18.2` expression in `CLDN18.2`-low tumors could expand patient eligibility, as recently illustrated for cytotoxic cell-cycle arrest by Takiguchi et al. [11], but requires selective activation of the `CLDN18.2` cis-regulatory program without derepressing lung `CLDN18.1`.

Here, we combine sequence-to-function regulatory modeling (AlphaGenome), systematic wet-lab single-cell drug perturbation profiling (Tahoe-100M), a controlled virtual-cell foundation model benchmark (CellGemma), and multi-omic human tumor analysis (TCGA-PAAD, TCGA-STAD, TCGA-LUAD) to dissect the isoform-selective transcriptional architecture of `CLDN18`, identify repurposable lung-sparing sensitization axes, and quantify the patient subgroup poised for pharmacological priming.

---

## 2. Results

### 2.1 Cis-Regulatory Dissection Reveals a Poised `CLDN18.2` Promoter and Dormant Distal Enhancers in Pancreas

We queried AlphaGenome (`dna_client.predict_interval`, 1 Mb GRCh38 window centered on `chr3:138,016,000`) across stomach (`UBERON:0000945`, `UBERON:0001199`), lung (`UBERON:0002048`, `UBERON:0008952`, `EFO:0001086`, `UBERON:0002170`), and pancreas (`UBERON:0001264`, `UBERON:0001150`, `EFO:0002713` [`Panc1`]) without introducing sequence variants (**Figure 1**).

Reference predictions reproduced the physiological stomach-versus-lung isoform switch: stomach exhibited strong Exon 1b (`CLDN18.2`) transcription (`RNA-seq = 3.40`, `CAGE = 14.52`, `H3K27ac = 886`) relative to Exon 1a (`CAGE = 1.05`; 13.9-fold preference), whereas lung switched to Exon 1a (`CLDN18.1` `RNA-seq = 1.04` vs. `0.19` for `CLDN18.2`; `DNASE = 0.50` vs. `0.15`). In pancreas and `Panc1`, however, the upstream `CLDN18.2` promoter was already transcriptionally poised (`CAGE = 7.56`, `DNASE = 0.28`, `ATAC = 0.23`) while the downstream lung `CLDN18.1` promoter remained silent (`RNA = 0.08`, `CAGE = 0.36`). Despite promoter poising, steady-state `CLDN18` RNA in pancreas remained 11.8-fold lower than in stomach (`0.29` vs. `3.40`), coinciding with dormancy of two stomach-specific distal enhancers: `E-10.5kb` (`chr3:137,988,000–137,988,500`) and intronic `E+21kb` (`chr3:138,019,500–138,020,500`) (**Table 1**).

In silico saturation mutagenesis (7,368 SNVs scored via AlphaGenome Variant Impact, AVI) across both promoters and both distal enhancers mapped base-pair sensitivity onto a shared composite transcription-factor grammar—`FOXA1/2 + GATA4/6 + HNF1 + KLF5 + AP-1`—spanning all three `CLDN18.2`-selective elements (**Table 1**).

**Table 1. Cis-regulatory elements and saturation-mutagenesis motif dependencies across the `CLDN18` locus (GRCh38).**

| Element | GRCh38 Coordinates | Stomach vs. Lung vs. Pancreas Activity | Top AVI Variant (Phred) | Decoded Motif & Driving TF |
|---|---|---|---|---|
| `E-10.5kb` enhancer | `chr3:137,988,000–137,988,500` | DNASE `0.34` vs. `0.07` vs. `0.13`; H3K27ac `528` vs. `128` | `chr3:137988297:G>T` (`24.57`); `chr3:137988319:T>G` (`24.50`) | `TTGTTTGCTCT` (`FOXA1/2`, driving `CLDN18` RNA) + `AP-1/BATF` |
| `CLDN18.2` promoter (Exon 1b) | `chr3:137,998,580–137,999,088` | CAGE `14.52` vs. `1.59` vs. `7.56`; RNA `3.40` vs. `0.19` vs. `0.29` | `chr3:137998662:G>T` (`30.95`); `137998618:A>G` (`26.35`); `137998595:G>T` (`25.48`); `137998699:A>G` (`25.11`) | `TTAATC` (`HNF1`, -140 bp); `GTAAACA` (`FOXA1/2`, -117 bp); `TGACTCTT` (`AP-1/CREB`, -73 bp); `AGATAA` (`GATA4/6`, -36 bp) |
| `CLDN18.1` promoter (Exon 1a) | `chr3:138,010,000–138,010,445` | Lung active (DNASE `0.50`, RNA `1.04`); Pancreas silent (`RNA 0.08`) | `chr3:138010087:A>T` (`29.15`) | Separate downstream lung promoter (+11.43 kb) |
| `E+21kb` intronic enhancer | `chr3:138,019,500–138,020,500` | H3K27ac `602–638` vs. `226–244`; DNASE `0.21` vs. `0.09` vs. `0.11` | `chr3:138019992:A>G` (`25.00`); `chr3:138019969:T>C` (`24.73`) | 34-bp module: 7/7 `AP-1` (`TGACTCA`) + tandem `GATA4/6` (`TTATCA`/`TGATAA`) |

![Figure 1. AlphaGenome cis-regulatory architecture of CLDN18.2 versus CLDN18.1.](../results/fig1_alphagenome_cldn18_switches.png)

---

### 2.2 Single-Cell Perturbation Audit Identifies Five Lung-Sparing Pharmacological Axes

To identify small molecules capable of activating this program in living cells without inducing `CLDN18` in lung epithelium, we extracted 64,066 pseudobulk DESeq2 differential expression records (5,338 `CLDN18` drug–dose–cell tests) from Tahoe-100M across gastric (`KATO III`, `SNU-1`), pancreatic (`Hs 766T`, `Panc 03.27`, `PANC-1`), and lung (`A549`) lines (**Figure 2**).

Unbiased mechanism-of-action (MOA) enrichment across all tested classes (`padj < 0.05`, `log2FC > 0.5`, `n_cells_trt ≥ 200`) identified four significantly enriched classes: mTOR inhibitors (Fisher exact p = 0.0019; 12.3% hit rate), proteasome inhibitors (p = 0.0048; 17.2% hit rate), microtubule inhibitors (p = 0.0216; 9.7% hit rate), and PI3K/AKT inhibitors (Mann-Whitney U p = 0.0127; mean `log2FC = +0.263`). Requiring significant GI tumor induction (`padj < 0.05`, `n_cells_trt ≥ 200`), absence of lung `A549` induction, and zero prior `CLDN18.2` clinical trials yielded five prioritized pharmacological axes (**Table 2**).

**Table 2. Prioritized lung-sparing pharmacological axes from the Tahoe-100M perturbation audit (all zero prior `CLDN18.2` clinical trials).**

| Axis | Representative Drugs (Status) | GI Tumor Wet-Lab Evidence (`n_cells_trt`) | Lung `A549` Control | Co-Induced AlphaGenome TFs (`padj < 0.05`) |
|---|---|---|---|---|
| Proteasome (`PSMB5`) | `Bortezomib` (FDA), `Ixazomib` (FDA) | `KATO III` 0.05/0.5/5 µM: `+1.25 / +1.19 / +1.31` (padj = 8.9×10⁻¹⁶); `SNU-1` 0.5 µM: `+3.69` (padj = 0.011) | 0.5 µM `-0.13` (padj = 0.91); 5 µM `-1.28` | `JUN` (`+0.95`), `FOXA2` (`+0.45`) |
| PI3K → AKT → mTOR | `Alpelisib` (FDA), `Ipatasertib` (Ph3), `Capivasertib` (FDA), `Temsirolimus` (FDA), `Sapanisertib` (Ph2) | `Ipatasertib` 0.5 µM: `KATO III` `+1.46` (padj = 6.0×10⁻¹³) + `PANC-1` `+2.51` (padj = 0.0064); `Capivasertib` 0.05 µM: `KATO III` `+0.58` (padj = 0.011); `Alpelisib`: `KATO III` `+1.49`; `Temsirolimus`: `Hs 766T` `+2.74` (padj = 0.017) | `Alpelisib` padj = 0.58; `Capivasertib` `-1.76`; `Temsirolimus` padj = 0.70–0.90 | `PANC-1` `Ipatasertib`: `HNF1B` (`+1.87`), `GATA6` (`+1.48`), `KLF5` (`+1.03`), `FOXA2` (`+0.69`) |
| ROCK1/2 | `Hydroxyfasudil` (active metabolite), `Belumosudil` (FDA) | `Hydroxyfasudil`: `KATO III` 0.05 µM `+0.66` → 0.5 µM `+1.67` (padj = 7.79×10⁻²⁵, n = 1,426); `Belumosudil` 0.5 µM: `KATO III` `+0.66` (padj = 0.0012) + `PANC-1` `+1.51` (padj = 0.023) | `Hydroxyfasudil` 0.5 µM padj = 0.40, 5 µM `-1.86`; `Belumosudil` 0.5 µM `-0.23` (padj = 0.86) | `FOXA2` (`+0.76`), `JUN` (`+0.54`), `GATA6` (`+0.41`), `KLF5` (`+0.14`) |
| HIF-2α (`EPAS1`) | `Belzutifan` (FDA) | 0.5 µM cross-line: `KATO III` `+0.80` (padj = 7.3×10⁻⁶) + `PANC-1` `+2.26` (padj = 0.0025) | 0.5 µM `-0.43` (padj = 0.76) | `FOXA2` (`+0.36`); trend `HNF1B` (`+1.18`), `GATA6` (`+0.68`) |
| Translation (`eIF4E`/ribosome) | `4EGI-1` (tool), `Harringtonine` (tool; FDA analog `Omacetaxine`) | `4EGI-1`: `KATO III` `+1.24 / +1.62` (padj = 4.6×10⁻¹⁵); `Harringtonine` 0.5 µM: `Hs 766T` `+1.18` (padj = 0.0075) + `KATO III` `+0.43` (padj = 0.024) | `4EGI-1` `-0.40` to `-2.06`; `Harringtonine` 5 µM `-2.90` | `Hs 766T` `Harringtonine`: `GATA4` (`+1.97`), `JUN` (`+1.17`), `HNF4A` (`+0.87`), `FOXA2` (`+0.79`) |

As an independent positive control, the same ranking recovered `Irinotecan` (`KATO III` `+1.35 log2FC`, padj = 4.5×10⁻¹⁰), consistent with the recent demonstration that irinotecan-induced cell-cycle arrest elevates `CLDN18.2` and zolbetuximab cytotoxicity [11]. Two internal failure-mode checks refined candidate selection: (i) `Mebendazole` was excluded as a pan-GI lead despite induction in `Hs 766T` (`+2.15`, padj = 2.0×10⁻⁵) because it significantly repressed `CLDN18` in `KATO III` (`-0.93`, padj = 0.0022); and (ii) `Harringtonine` displayed a narrow sub-micromolar activation window (`0.5 µM` induction reversing to `-2.50` at `5.0 µM` due to global translational arrest).

Across all 1,290 perturbation tests in `KATO III` (`n_cells_trt ≥ 200`), wet-lab `CLDN18` `log2FC` correlated significantly with the exact transcription factors nominated from DNA sequence by AlphaGenome (**Figure 3**): `FOXA2` (Spearman ρ = +0.193, p = 2.53×10⁻¹²), `HNF1B` (ρ = +0.185, p = 2.32×10⁻¹¹; Pearson r = +0.313), `JUN` (ρ = +0.170, p = 8.51×10⁻¹⁰), `GATA6` (ρ = +0.100, p = 3.43×10⁻⁴), and `KLF5` (ρ = +0.084, p = 2.68×10⁻³; pan-GI n = 3,889: `KLF5` p = 2.72×10⁻¹⁰, `FOXA2` p = 3.04×10⁻⁸).

![Figure 2. Systematic wet-lab discovery of lung-sparing CLDN18 inducers in Tahoe-100M.](../results/fig2_wetlab_cldn18_discovery_landscape.png)

![Figure 3. Independent wet-lab validation of AlphaGenome's CLDN18.2 transcription factor code.](../results/fig3_cross_modal_tf_validation.png)

---

### 2.3 Validation Across 1,099 Human Primary Tumors (`TCGA-PAAD`, `TCGA-STAD`, `TCGA-LUAD`)

We next evaluated whether the cis-regulatory TF signature, poised patient stratification, and organ-specific drug-target relationships hold across primary human tumors from TCGA PanCancer Atlas (`PAAD` n = 177, `STAD` n = 412, and lung comparator `LUAD` n = 510) combined with matched HM450 methylation and RPPA proteomics (**Figure 4**).

1. **Lineage-specific TF validation:** A four-factor GI pioneer score (`GI-4`: mean z-score of `GATA4`, `GATA6`, `HNF1B`, `FOXA2`) strongly correlated with `CLDN18` mRNA in `TCGA-PAAD` (ρ = +0.607, p = 3.55×10⁻¹⁹) and `TCGA-STAD` (ρ = +0.485, p = 1.21×10⁻²⁵). Individual top `PAAD` correlates included `GATA4` (ρ = +0.576, FDR = 3.93×10⁻¹⁶), `GATA6` (ρ = +0.535, FDR = 1.23×10⁻¹³), `HNF4A` (ρ = +0.459, FDR = 6.57×10⁻¹⁰), and `KLF5` (ρ = +0.419, FDR = 3.12×10⁻⁸). Conversely, the lung `CLDN18.1` regulator `NKX2-1` showed no correlation in `PAAD` (ρ = +0.047, FDR = 0.59) or `STAD` (ρ = +0.002, FDR = 0.97), while correlating significantly with `CLDN18` exclusively in `LUAD` (ρ = +0.146, FDR = 1.77×10⁻³).
2. **Prevalence of the `CLDN18`-low, GI-TF-poised subgroup:** Applying a clinically calibrated 35% `CLDN18`-high eligibility cutoff (`Q65` = 7,876 RSEM in `PAAD`; 8,592 RSEM in `STAD`) partitioned the remaining 65% currently ineligible tumors into `CLDN18`-low poised (above-median `FOXA2/HNF1B/GATA6/KLF5` score) versus non-poised strata. Poised `CLDN18`-low tumors accounted for **24.9% of all `PAAD` patients** (38.3% of ineligible) and **28.2% of all `STAD` patients** (43.3% of ineligible), retaining 2.9- to 3.9-fold higher basal `CLDN18` than non-poised tumors (`PAAD` median 2,042 vs. 527 RSEM, MWU p = 5.37×10⁻⁴; `STAD` 1,874 vs. 645 RSEM, p = 1.75×10⁻³). Within `TCGA-STAD` molecular subtypes [8], poised `CLDN18`-low tumors were enriched in `STAD-MSI` (34.2%), `STAD-CIN` (31.8%), `TP53`-mutant (33.7%), and `PIK3CA`-mutant (32.4%) cancers, whereas `STAD-EBV` was predominantly `CLDN18`-high (73.3%, p = 1.16×10⁻⁶) and `STAD-GS` was predominantly non-poised (62.0%).
3. **Organ-matched drug-target elevation and opposite-sign lung protection:** Comparing `CLDN18`-low poised tumors directly against `CLDN18`-high tumors revealed significant elevation of our wet-lab drug targets in the corresponding GI cancer type:
   - In `TCGA-PAAD`, poised `CLDN18`-low tumors exhibited significantly higher `EPAS1` (HIF-2α, Belzutifan target: Cohen's d = +0.51, MWU p = 3.42×10⁻⁴; cohort-wide ρ = -0.223, FDR = 7.39×10⁻³), `MTOR` (d = +0.57, p = 2.56×10⁻³), and `PI3K/AKT/mTOR` pathway scores (p = 0.035; ρ = -0.192). In matched `PAAD` RPPA proteomics (n = 115), `EIF4EBP1` (4E-BP1, the endogenous translation repressor antagonized by mTOR and mimicked by `4EGI-1`) was the strongest positive protein correlate of `CLDN18` (ρ = +0.255, p = 0.0060).
   - In lung `TCGA-LUAD` (n = 510), `EPAS1` reversed direction completely, correlating positively with `CLDN18` (ρ = +0.256, FDR = 1.98×10⁻⁸) and declining in poised low-`CLDN18` lung tumors (d = -0.38, p = 1.38×10⁻³), consistent with the lung-sparing behavior of Belzutifan in `A549`.
   - In `TCGA-STAD`, poised `CLDN18`-low tumors exhibited elevated `ROCK2` (target of `Hydroxyfasudil` and `Belumosudil`: d = +0.43, p = 3.89×10⁻³; cohort-wide ρ = -0.201, FDR = 1.78×10⁻⁴), whereas `LUAD` showed no `ROCK2` anti-correlation (d = -0.14, p = 0.23).
4. **DNA methylation as a secondary epigenetic gate:** `CLDN18` HM450 methylation beta values strongly anti-correlated with `CLDN18` mRNA across all three tumor types (`PAAD` ρ = -0.706, FDR = 1.04×10⁻²⁶; `STAD` ρ = -0.645, FDR = 2.48×10⁻⁴³; `LUAD` ρ = -0.592, FDR = 1.61×10⁻⁴²). Whereas 77.8%–80.6% of `CLDN18`-high tumors were hypomethylated (`β < 0.85`), 15.9% (`PAAD`) to 18.3% (`STAD`) of poised `CLDN18`-low tumors were hypomethylated and 81.7%–84.1% remained hypermethylated (`β ≥ 0.85`).

![Figure 4. Multi-omic validation across 1,099 primary human TCGA tumors (PAAD, STAD, LUAD).](../results/fig4_tcga_patient_validation.png)

---

### 2.4 Controlled Evaluation of CellGemma (`google/cellgemma-e4b`)

We benchmarked `google/cellgemma-e4b` across 1,436 NVIDIA A100-40GB generations spanning two screens: (i) 172 FDA-approved drugs (137 unseen in Tahoe-100M) on five `CLDN18 = 0.0000` DMSO baselines (`PANC-1`, `MIA PaCa-2`, `AsPC-1`, `SNU-1`, `A549`; 836 generations); and (ii) a calibrated 60-drug panel (12 Tahoe wet-lab positive benchmarks, 8 wet-lab negative controls, 10 mechanism-matched FDA analogs, and 30 unseen FDA controls) across four poised GI lines (`KATO III`, `Hs 766T`, `Panc 03.27`, `CFPAC-1`) plus `A549` at `0.5 µM` (600 generations) (**Figure 5**).

Even in `KATO III`—the highest `CLDN18`-expressing line in Tahoe-100M (`baseMean = 56.3`)—`CLDN18` ranked `#6,457` out of 19,593 genes in CellGemma's normalized DMSO baseline (`#9,893` in `Hs 766T`, `#12,136` in `CFPAC-1`, `#12,250` in `A549`). Because CellGemma truncates its `Source:` context to the top 1,000 expressed genes and predicts residual rank shifts for approximately 128 high-variance genes, it emitted `0/600` direct `+CLDN18` tokens (`ROC-AUC = 0.500`, MWU p = 1.0 on positives vs. negatives).

In contrast, evaluating global predicted perturbation signatures (`top15_up` Jaccard overlap across GI lines) demonstrated strong zero-shot generalization from chemical SMILES to mechanism-matched wet-lab twins for three FDA drugs absent from Tahoe-100M: `Omacetaxine Mepesuccinate` matched `Harringtonine` at rank `1/59` (100.0th percentile) and ranked `#1` overall on GI core TF activation; `Inavolisib` matched `Alpelisib` at rank `4/59` (94.8th percentile, `J = 0.27`, 29 shared genes); and `Netarsudil` matched `Hydroxyfasudil` at rank `5/59` (93.1st percentile, `J = 0.44`, 37 shared genes).

![Figure 5. CellGemma poised-baseline visibility limit and zero-shot analog twin matching.](../results/fig5_cellgemma_audit_and_twins.png)

---

## 3. Discussion and Limitations

Integrating sequence-level regulatory modeling, large-scale single-cell perturbation data, and primary human tumor multi-omics converges on a coherent working model: approximately 25%–28% of pancreatic and gastric cancer patients lack clinical `CLDN18.2` positivity despite retaining the GI lineage pioneer factors (`GATA4/GATA6/HNF1B/FOXA2`) required to drive the `CLDN18.2` promoter and enhancers. In these poised tumors, targetable signaling pathways—`EPAS1` (HIF-2α) and `MTOR` in pancreas, `ROCK2` in stomach—are elevated and suppressive, providing a mechanistic rationale for lung-sparing pharmacological priming.

Five limitations must be resolved experimentally before any translational inference:

1. **Isoform resolution:** 3'-end scRNA-seq (Tahoe-100M) and gene-level RSEM (TCGA) measure aggregate `CLDN18` transcripts rather than directly distinguishing Exon 1b (`CLDN18.2`) from Exon 1a (`CLDN18.1`). Although promoter chromatin, lung-negative counter-screening, and `NKX2-1` orthogonality support `CLDN18.2` specificity, exon-junction RT-qPCR is the mandatory first bench gate.
2. **Transcript-to-membrane translation:** Elevated `CLDN18.2` mRNA does not guarantee folded ECL1 display at the plasma membrane or enhanced antibody-dependent cellular cytotoxicity (ADCC). Live-cell flow cytometry with zolbetuximab (IMAB362) and PBMC ADCC assays are required.
3. **Normal alveolar safety model:** `A549` is a lung adenocarcinoma cell line and imperfectly models healthy human alveolar type I/II pneumocytes. Lead compounds passing tumor RT-qPCR must be counter-screened in primary human alveolar epithelial cells.
4. **Tumor purity in bulk TCGA:** Bulk RNA-seq in `TCGA-PAAD` (characterized by dense desmoplastic stroma) and `TCGA-STAD` reflects mixed epithelial and stromal compartments [9, 12]; epithelial purity variation could contribute to variance in `CLDN18` and TF estimates, although the opposite-sign behavior of `EPAS1` between `PAAD` and `LUAD` and the dynamic perturbation concordance in pure cell lines argue against a purely compositional artifact.
5. **Epigenetic methylation gate:** Because 81.7%–84.1% of poised `CLDN18`-low human tumors exhibit promoter DNA hypermethylation (`β ≥ 0.85`), single-agent pathway inhibition may yield larger fold-induction in hypomethylated tumors than in hypermethylated tumors; parallel testing with a low-dose hypomethylating pre-pulse (`Azacitidine` or `Decitabine`, 100 nM) is therefore built into our proposed validation protocol (`docs/wetlab_validation_protocol.md`).

---

## 4. Methods

### 4.1 Genomic Coordinates and Tissue Baselines
Gene models and exon coordinates for `CLDN18` (`ENSG00000066405`, GRCh38, `+` strand) were retrieved from Ensembl REST API and verified by N-terminal protein translation (`ENST00000343735` / `ENSP00000340939` = `CLDN18.2`; `ENST00000183605` / `ENSP00000183605` = `CLDN18.1`). Normal tissue TPM baselines were retrieved from GTEx v10 (`ENSG00000066405.13`). Clinical trial and literature novelty checks were performed via ClinicalTrials.gov API v2 and NCBI PubMed E-utilities.

### 4.2 AlphaGenome Regulatory Prediction and Mutagenesis
Reference regulatory tracks (`RNA_SEQ`, `CAGE`, `DNASE`, `ATAC`, `CHIP_HISTONE`, `CHIP_TF`) were generated with `alphagenome==2.0.0` (`alphagenome.models.v1.dna_client`) over a 1 Mb GRCh38 interval centered on `chr3:138,016,000` (`scripts/01_alphagenome_cldn18_switches.py`). Putative enhancers were identified by binning signal in 500-bp windows and computing Stomach/Lung and Stomach/Pancreas fold-ratios. Single-nucleotide saturation mutagenesis was performed across the `CLDN18.2` promoter (2,562 SNVs), `CLDN18.1` promoter (2,343 SNVs), `E-10.5kb` (2,103 SNVs), and `E+21kb` (2,703 SNVs) via AlphaGenome Variant Impact (AVI) Phred scores and track-level attribution.

### 4.3 Tahoe-100M Single-Cell Perturbation Audit
Pseudobulk DESeq2 summary tables from `tahoebio/Tahoe-100M` (88 shards covering `KATO III`, `Hs 766T`, `Panc 03.27`, `PANC-1`, `SNU-1`, `A549`) were extracted for `CLDN18`, ten AlphaGenome-derived GI transcription factors (`FOXA1`, `FOXA2`, `GATA4`, `GATA6`, `HNF1A`, `HNF1B`, `HNF4A`, `FOS`, `JUN`, `KLF5`), and `NKX2-1` (`scripts/05_tahoe_wetlab_fast.py`). MOA enrichment used two-sided Fisher's exact tests (hit criteria: `padj < 0.05`, `log2FC > 0.5`, `n_cells_trt ≥ 200`) and Mann-Whitney U tests on continuous `log2FC` (`scripts/06_synthesize_and_redteam.py`). Cross-perturbation TF concordance was evaluated by Spearman rank and Pearson correlation across all `n_cells_trt ≥ 200` tests.

### 4.4 CellGemma (`google/cellgemma-e4b`) Benchmarking
Real Tahoe-100M `DMSO_TF` single-cell counts were aggregated per cell line and normalized to CellGemma's exact training scale (`log1p(raw / sum * 1543.0)`). Inference was run in `bfloat16` (`transformers>=5.0`, `temperature=0.7`, `max_new_tokens=512`, 2 replicates per drug–cell condition) across four parallel NVIDIA A100-40GB GPUs on Modal (`scripts/04_modal_cellgemma_screen.py`, `scripts/08b_modal_cellgemma_poised_screen.py`), followed by Tahoe MLP residual decoding. Calibration against wet-lab ground truth used Mann-Whitney U / ROC-AUC; zero-shot analog similarity used Jaccard overlap of pooled GI `top15_up` gene sets (`scripts/08c_analyze_poised_cellgemma.py`).

### 4.5 TCGA Multi-Omic Human Tumor Analysis
Continuous RSEM mRNA expression, RPPA protein levels, somatic mutations, and patient clinical subtypes for `paad_tcga_pan_can_atlas_2018` (n = 177), `stad_tcga_pan_can_atlas_2018` (n = 412), and `luad_tcga_pan_can_atlas_2018` (n = 510), together with matched Firehose Legacy HM450 `CLDN18` DNA methylation (`paad_tcga`, `stad_tcga`, `luad_tcga`), were queried from cBioPortal (`scripts/09_tcga_patient_validation.py`) [10]. Expression values were transformed as `log2(RSEM + 1)` and standardized within each cohort (`skipna=True`) to form composite TF and pathway scores. Multiple testing was controlled with Benjamini-Hochberg FDR; group comparisons used two-sided Mann-Whitney U tests and Cohen's d.

---

## 5. Data and Code Availability

All analysis scripts, curated drug panels, TCGA tables, statistical outputs, and figure-generation code are openly available under the MIT License in this repository (`scripts/01` through `scripts/11`). Primary datasets and models are publicly available from their original sources: AlphaGenome (`deepmind.google/science/alphagenome`), CellGemma (`huggingface.co/google/cellgemma-e4b`, Apache 2.0), Tahoe-100M (`huggingface.co/datasets/tahoebio/Tahoe-100M`, CC0-1.0), TCGA via cBioPortal (`cbioportal.org`), Ensembl (`ensembl.org`), GTEx (`gtexportal.org`), and ChEMBL (`ebi.ac.uk/chembl`).

---

## 6. References

1. Shitara K, Lordick F, Bang YJ, et al. Zolbetuximab plus mFOLFOX6 in patients with CLDN18.2-positive, HER2-negative, untreated, locally advanced unresectable or metastatic gastric or gastro-oesophageal junction adenocarcinoma (SPOTLIGHT): a multicentre, randomised, double-blind, phase 3 trial. *Lancet*. 2023;401:1655–1668. doi:10.1016/S0140-6736(23)00620-7 (PMID: 37068504).
2. Shah MA, Shitara K, Ajani JA, et al. Zolbetuximab plus CAPOX in CLDN18.2-positive gastric or gastroesophageal junction adenocarcinoma: the randomized, phase 3 GLOW trial. *Nat Med*. 2023;29:2133–2141. doi:10.1038/s41591-023-02465-7 (PMID: 37524953).
3. Sahin U, Koslowski M, Dhaene K, et al. Claudin-18 splice variant 2 is a pan-cancer target suitable for therapeutic antibody development. *Clin Cancer Res*. 2008;14:7624–7634. doi:10.1158/1078-0432.CCR-08-1547 (PMID: 19047087).
4. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science*. 2020;369:1318–1330. doi:10.1126/science.aaz1776 (PMID: 32913098).
5. Google DeepMind. AlphaGenome API and Atlas (`alphagenome` v2.0.0). Available at: https://deepmind.google.com/science/alphagenome/.
6. Tahoe Bio / Vevo Therapeutics. Tahoe-100M single-cell perturbation atlas (`tahoebio/Tahoe-100M`, CC0-1.0). Available at: https://huggingface.co/datasets/tahoebio/Tahoe-100M.
7. Google DeepMind. CellGemma (`google/cellgemma-e4b`, Apache 2.0). Available at: https://huggingface.co/google/cellgemma-e4b.
8. Cancer Genome Atlas Research Network. Comprehensive molecular characterization of gastric adenocarcinoma. *Nature*. 2014;513:202–209. doi:10.1038/nature13480 (PMID: 25079317).
9. Cancer Genome Atlas Research Network. Integrated Genomic Characterization of Pancreatic Ductal Adenocarcinoma. *Cancer Cell*. 2017;32:185–203.e13. doi:10.1016/j.ccell.2017.07.007 (PMID: 28810144).
10. Cerami E, Gao J, Dogrusoz U, et al. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. *Cancer Discov*. 2012;2:401–404. doi:10.1158/2159-8290.CD-12-0095 (PMID: 22588877).
11. Takiguchi C, et al. Chemotherapy-induced cell cycle arrest is associated with increased claudin-18 isoform 2 expression and enhanced zolbetuximab-mediated cytotoxicity in gastric cancer. *J Gastroenterol*. 2026. doi:10.1007/s00535-026-02443-z (PMID: 42133042).
12. Moffitt RA, Marayati R, Flate EL, et al. Virtual microdissection identifies distinct tumor- and stroma-specific subtypes of pancreatic ductal adenocarcinoma. *Nat Genet*. 2015;47:1168–1178. doi:10.1038/ng.3398 (PMID: 26343385).
