"""Generate all six publication figures (300 DPI) in a unified clean technical-report aesthetic.

Figures written to `results/`:
  - fig1_overview_and_matrix.png        (Study architecture, CLDN18 locus schematic, cross-modal evidence matrix)
  - fig2_alphagenome_cldn18_switches.png (AlphaGenome DNASE, H3K27ac, and isoform selectivity)
  - fig3_wetlab_discovery_landscape.png  (Tahoe-100M MOA enrichment and tumor vs. lung safety scatter)
  - fig4_cross_modal_tf_validation.png   (Lead-hit TF heatmap and KATO III global TF correlation)
  - fig5_tcga_patient_validation.png     (1,099-patient TCGA PAAD/STAD/LUAD multi-omic validation)
  - fig6_cellgemma_audit_and_twins.png   (CellGemma top-1,000 visibility limit and zero-shot twin recovery)
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"

# Unified technical-report palette (inspired by DeepMind / Nature Biotechnology aesthetics)
C_BLUE = "#2B7BBA"
C_BLUE_LT = "#D6E8F7"
C_CORAL = "#D95F4B"
C_CORAL_LT = "#FADCD7"
C_TEAL = "#2CA089"
C_TEAL_LT = "#D4F0EA"
C_AMBER = "#E39B38"
C_AMBER_LT = "#FCEBD2"
C_VIOLET = "#6F63A8"
C_SLATE = "#64748B"
C_GRAY_LT = "#E2E8F0"
C_DARK = "#1E293B"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.8,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.8,
        "axes.edgecolor": "#475569",
        "axes.linewidth": 0.7,
        "xtick.color": "#334155",
        "ytick.color": "#334155",
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "grid.color": "#E2E8F0",
        "grid.linewidth": 0.6,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.dpi": 300,
    }
)


def panel_tag(ax: plt.Axes, letter: str, x: float = -0.09, y: float = 1.07) -> None:
    ax.text(
        x, y, f"({letter})",
        transform=ax.transAxes,
        fontsize=10.5,
        fontweight="bold",
        color=C_DARK,
        va="bottom",
        ha="left",
    )


def save_fig(fig: plt.Figure, filename: str) -> Path:
    out = RESULTS_DIR / filename
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved -> {out}")
    return out


# =============================================================================
# FIGURE 1: Study Overview, CLDN18 Isoform Switch Schematic, & Evidence Matrix
# =============================================================================
def make_fig1_overview() -> None:
    fig = plt.figure(figsize=(12.2, 8.2))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.15, 1.15, 2.05], hspace=0.42)

    # (a) Cross-modal workflow schematic
    ax_a = fig.add_subplot(gs[0])
    ax_a.axis("off")
    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(0, 24)
    ax_a.text(-1.2, 22.8, "(a)", fontsize=10.5, fontweight="bold", color=C_DARK)

    stages = [
        ("1. Cis-Regulatory Map", "AlphaGenome (1 Mb GRCh38)\n7,368-SNV mutagenesis\nStomach · Pancreas · Lung", C_BLUE, "#EEF6FC"),
        ("2. Single-Cell Audit", "Tahoe-100M DESeq2\n5,338 CLDN18 drug tests\nGI tumor vs. A549 lung", C_CORAL, "#FDF2F0"),
        ("3. Virtual Cell Audit", "CellGemma (e4b, 4x A100)\n1,436 gens · 60-drug cal.\nVisibility vs. twin match", C_VIOLET, "#F3F1FA"),
        ("4. Human Tumors", "TCGA Multi-Omics (n=1,099)\nPAAD · STAD · LUAD\nRNA · HM450 · RPPA", C_TEAL, "#EDF8F5"),
        ("5. Bench Protocol", "2-Week Validation\nExon 1b/1a RT-qPCR\nZolbetuximab flow/ADCC", C_AMBER, "#FEF7EC"),
    ]
    xs = [1.0, 21.0, 41.0, 61.0, 81.0]
    bw, bh = 17.5, 18.0
    for i, ((title, body, edge, fill), x0) in enumerate(zip(stages, xs)):
        box = mpatches.FancyBboxPatch(
            (x0, 2.2), bw, bh,
            boxstyle="round,pad=0.6,rounding_size=1.4",
            linewidth=1.2, edgecolor=edge, facecolor=fill,
        )
        ax_a.add_patch(box)
        ax_a.text(x0 + bw / 2, 17.0, title, ha="center", va="center", fontsize=8.5, fontweight="bold", color=edge)
        ax_a.text(x0 + bw / 2, 9.2, body, ha="center", va="center", fontsize=7.6, color=C_DARK, linespacing=1.35)
        if i < len(stages) - 1:
            ax_a.annotate(
                "", xy=(xs[i + 1] - 0.5, 11.2), xytext=(x0 + bw + 0.5, 11.2),
                arrowprops=dict(arrowstyle="-|>", color="#64748B", lw=1.2, mutation_scale=11),
            )

    # (b) CLDN18 dual-promoter & enhancer locus schematic
    ax_b = fig.add_subplot(gs[1])
    ax_b.axis("off")
    ax_b.set_xlim(-22, 43)
    ax_b.set_ylim(-2.8, 22.5)
    ax_b.text(-22.8, 20.8, "(b)", fontsize=10.5, fontweight="bold", color=C_DARK)

    # Backbone DNA line
    ax_b.plot([-19, 41], [9.5, 9.5], color="#334155", lw=1.8, zorder=1)
    ax_b.text(-19, -1.6, "chr3q22.3 (+ strand, GRCh38)   |   Distance relative to CLDN18.2 TSS (chr3:137,998,735)", fontsize=7.5, color=C_SLATE)

    # Elements
    elems = [
        (-10.5, 4.4, "E-10.5kb\nEnhancer", "FOXA1/2 + AP-1\nDormant in PDAC", C_CORAL, "#FCE6E2"),
        (0.0, 5.0, "Exon 1b\nCLDN18.2", "HNF1·FOXA·AP-1·GATA\nPoised in PDAC", C_CORAL, "#F8CFC7"),
        (11.43, 5.0, "Exon 1a\nCLDN18.1", "Lung NKX2-1\nSilent in PDAC", C_BLUE, "#D6E8F7"),
        (21.0, 4.4, "E+21kb\nEnhancer", "AP-1 + 2x GATA4/6\nDormant in PDAC", C_CORAL, "#FCE6E2"),
        (33.2, 12.2, "Shared Exons 2–5\n(100% identical aa 70–261)", "Common transmembrane\ncore", "#475569", "#F1F5F9"),
    ]
    for cx, w, lbl, sub, edge, fill in elems:
        rect = mpatches.FancyBboxPatch(
            (cx - w / 2, 6.2), w, 6.6,
            boxstyle="round,pad=0.25,rounding_size=0.6",
            linewidth=1.1, edgecolor=edge, facecolor=fill, zorder=3,
        )
        ax_b.add_patch(rect)
        ax_b.text(cx, 9.5, lbl, ha="center", va="center", fontsize=7.5, fontweight="bold", color=C_DARK, zorder=4)
        ax_b.text(cx, 3.0, sub, ha="center", va="center", fontsize=6.9, color=edge, linespacing=1.22)

    # Enhancer-promoter looping arcs (stomach/primed GI)
    arc1 = mpatches.FancyArrowPatch(
        (-10.5, 13.2), (-0.5, 13.2),
        connectionstyle="arc3,rad=-0.25", arrowstyle="-|>",
        color=C_CORAL, lw=1.3, ls="--", mutation_scale=10,
    )
    arc2 = mpatches.FancyArrowPatch(
        (21.0, 13.2), (0.6, 13.2),
        connectionstyle="arc3,rad=0.18", arrowstyle="-|>",
        color=C_CORAL, lw=1.3, ls="--", mutation_scale=10,
    )
    ax_b.add_patch(arc1)
    ax_b.add_patch(arc2)
    ax_b.text(5.2, 20.1, "Stomach / Drug-Primed GI Loop  (CLDN18.2 ON · 11.43 kb upstream of Lung Exon 1a)",
              ha="center", va="center", fontsize=7.8, fontweight="bold", color=C_CORAL)

    # (c) Cross-modal evidence matrix across the 5 drug axes + benchmark
    ax_c = fig.add_subplot(gs[2])
    panel_tag(ax_c, "c", x=-0.16, y=1.08)

    rows = [
        "PI3K / AKT / mTOR\n(Alpelisib · Capivasertib · Temsir.)",
        "ROCK1 / ROCK2\n(Hydroxyfasudil · Belumosudil)",
        "Proteasome (PSMB5)\n(Bortezomib · Ixazomib)",
        "HIF-2a (EPAS1)\n(Belzutifan)",
        "Translation (eIF4E/Ribo)\n(4EGI-1 · Harringtonine · Omacet.)",
        "Positive Benchmark\n(Irinotecan; Takiguchi 2026)",
    ]
    cols = [
        "Tahoe Gastric\n(KATO III / SNU-1)",
        "Tahoe Pancreas\n(PANC-1 / Hs 766T)",
        "Lung Safety\n(A549 Control)",
        "AlphaGenome\nTF Co-Activation",
        "TCGA Human\nTarget Support",
        "CellGemma\nZero-Shot Twin",
    ]
    # Quantitative score 0..3 for color shading, plus crisp exact annotation strings
    score_mat = np.array([
        [3.0, 3.0, 3.0, 3.0, 2.5, 2.8],
        [3.0, 2.6, 3.0, 3.0, 3.0, 2.7],
        [3.0, 0.8, 3.0, 2.4, 1.0, 1.0],
        [2.6, 2.9, 3.0, 2.2, 2.8, 1.0],
        [2.9, 2.5, 3.0, 3.0, 2.4, 3.0],
        [2.8, 1.0, 2.5, 2.2, 1.0, 1.0],
    ])
    annot = [
        ["+1.49 / +1.46\npadj=6e-13", "+2.51 / +2.74\npadj=0.006", "Safe\npadj=0.58–0.90", "HNF1B·GATA6\nKLF5·FOXA2", "PAAD MTOR up\n4E-BP1 p=0.006", "Inavolisib\n#4/59 (94.8%)"],
        ["+1.67 / +0.66\npadj=7.8e-25", "+1.51 (PANC-1)\npadj=0.023", "Safe\nA549 -0.23", "FOXA2·JUN\nGATA6·KLF5", "STAD ROCK2\npadj=3.4e-5*", "Netarsudil\n#5/59 (93.1%)"],
        ["+1.31 / +3.69\npadj=8.9e-16", "Not tested /\nlow UMI", "Safe\nA549 -0.13", "JUN·FOXA2\npadj<0.05", "Class enriched\np=0.0048", "Carfilzomib\n#33/59 (ns)"],
        ["+0.80 (KATO)\npadj=7.3e-6", "+2.26 (PANC-1)\npadj=0.0025", "Safe (-0.43)\nLUAD opp. sign", "FOXA2 (+0.36)\nHNF1B trend", "LUAD EPAS1+\np=5.3e-9*", "In Tahoe\n(no analog)"],
        ["+1.62 / +0.43\npadj=4.6e-15", "+1.18 (0.5uM)\npadj=0.0075", "Safe\nA549 -0.4/-2.9", "GATA4·JUN\nHNF4A·FOXA2", "PAAD 4E-BP1\nRPPA p=0.006", "Omacetaxine\n#1/59 (100%)"],
        ["+1.35 (KATO)\npadj=4.5e-10", "Line-dependent", "Safe\n(benchmark)", "GATA4·KLF5\npadj<0.05", "Literature ref.\nPMID:42133042", "In Tahoe\n(benchmark)"],
    ]

    cmap = sns.light_palette(C_BLUE, as_cmap=True)
    im = ax_c.imshow(score_mat, cmap=cmap, vmin=0.3, vmax=3.3, aspect="auto")
    ax_c.set_xticks(np.arange(len(cols)))
    ax_c.set_xticklabels(cols, fontsize=8.0, fontweight="bold", color=C_DARK)
    ax_c.xaxis.tick_top()
    ax_c.set_yticks(np.arange(len(rows)))
    ax_c.set_yticklabels(rows, fontsize=7.9, color=C_DARK)
    for spine in ax_c.spines.values():
        spine.set_visible(False)
    ax_c.tick_params(length=0)

    # Grid lines between tiles
    for x in np.arange(-0.5, len(cols), 1):
        ax_c.axvline(x, color="white", lw=2.0)
    for y in np.arange(-0.5, len(rows), 1):
        ax_c.axhline(y, color="white", lw=2.0)

    for i in range(len(rows)):
        for j in range(len(cols)):
            txt_col = "white" if score_mat[i, j] >= 2.75 else C_DARK
            ax_c.text(j, i, annot[i][j], ha="center", va="center", fontsize=7.2, color=txt_col, fontweight="normal")

    save_fig(fig, "fig1_overview_and_matrix.png")


# =============================================================================
# FIGURE 2: AlphaGenome Cis-Regulatory Architecture
# =============================================================================
def make_fig2_alphagenome() -> None:
    bins = pd.read_csv(RESULTS_DIR / "cldn18_enhancer_bins_500bp.csv")
    iso = pd.read_csv(RESULTS_DIR / "cldn18_isoform_activity.csv")

    sub = bins[(bins["bin_start"] >= 137_975_000) & (bins["bin_end"] <= 138_040_000)].copy()
    x_kb = (0.5 * (sub["bin_start"] + sub["bin_end"]) - 137_998_735) / 1000.0

    fig, axes = plt.subplots(3, 1, figsize=(11.2, 7.6), gridspec_kw={"height_ratios": [1.1, 1.1, 1.05], "hspace": 0.44})

    # (a) DNASE accessibility
    ax = axes[0]
    panel_tag(ax, "a", x=-0.075, y=1.06)
    ax.plot(x_kb, sub["stomach_dnase"], color=C_CORAL, lw=1.7, label="Stomach (CLDN18.2 active)")
    ax.plot(x_kb, sub["pancreas_dnase"], color=C_TEAL, lw=1.4, label="Pancreas / Panc1 (poised)")
    ax.plot(x_kb, sub["lung_dnase"], color=C_BLUE, lw=1.4, label="Lung (CLDN18.1 active)")
    ax.fill_between(x_kb, 0, sub["stomach_dnase"], color=C_CORAL, alpha=0.08)
    for pos, lbl, col in [
        (-10.5, "E-10.5kb\n(FOXA1/2·AP-1)", C_CORAL),
        (0.0, "CLDN18.2 Prom\n(HNF1·FOXA·AP-1·GATA)", C_CORAL),
        (11.43, "CLDN18.1\nLung Prom", C_BLUE),
        (21.0, "E+21kb\n(AP-1·2x GATA)", C_CORAL),
    ]:
        ax.axvline(pos, color=col, ls="--", lw=0.85, alpha=0.75)
        ax.text(pos + 0.5, 0.39, lbl, color=col, fontsize=7.4, fontweight="bold", va="top")
    ax.set_ylabel("DNASE signal")
    ax.set_ylim(0, 0.46)
    ax.grid(axis="y", alpha=0.45)
    ax.legend(frameon=False, loc="upper right", fontsize=8.0)

    # (b) H3K27ac enhancer activity
    ax = axes[1]
    panel_tag(ax, "b", x=-0.075, y=1.06)
    ax.plot(x_kb, sub["stomach_h3k27ac"], color=C_CORAL, lw=1.7, label="Stomach")
    ax.plot(x_kb, sub["pancreas_h3k27ac"], color=C_TEAL, lw=1.4, label="Pancreas / Panc1")
    ax.plot(x_kb, sub["lung_h3k27ac"], color=C_BLUE, lw=1.4, label="Lung")
    ax.fill_between(x_kb, sub["pancreas_h3k27ac"], sub["stomach_h3k27ac"],
                    where=(sub["stomach_h3k27ac"] > sub["pancreas_h3k27ac"]), color=C_CORAL, alpha=0.10)
    for pos, col in [(-10.5, C_CORAL), (0.0, C_CORAL), (11.43, C_BLUE), (21.0, C_CORAL)]:
        ax.axvline(pos, color=col, ls="--", lw=0.85, alpha=0.75)
    ax.set_ylabel("H3K27ac signal")
    ax.set_xlabel("Distance from CLDN18.2 TSS (kb; chr3:137,998,735, GRCh38)")
    ax.grid(axis="y", alpha=0.45)

    # (c) Isoform RNA & CAGE grouped bars
    ax = axes[2]
    panel_tag(ax, "c", x=-0.075, y=1.06)
    tissues = ["stomach", "pancreas", "lung"]
    tlabels = ["Stomach\n(CLDN18.2 active)", "Pancreas / Panc1\n(poised promoter, low RNA)", "Lung\n(CLDN18.1 switch)"]
    e1b_rna = [float(iso[(iso["organ"] == t) & (iso["modality"] == "RNA_SEQ (+)")]["cldn18_2_exon1"].iloc[0]) for t in tissues]
    e1a_rna = [float(iso[(iso["organ"] == t) & (iso["modality"] == "RNA_SEQ (+)")]["cldn18_1_exon1"].iloc[0]) for t in tissues]
    p2_cage = [float(iso[(iso["organ"] == t) & (iso["modality"] == "CAGE (+)")]["cldn18_2_exon1"].iloc[0]) / 4.0 for t in tissues]
    p1_cage = [float(iso[(iso["organ"] == t) & (iso["modality"] == "CAGE (+)")]["cldn18_1_exon1"].iloc[0]) / 4.0 for t in tissues]

    x = np.arange(len(tissues))
    w = 0.19
    ax.bar(x - 1.5 * w, e1b_rna, w, color=C_CORAL, label="CLDN18.2 Exon 1b RNA-seq")
    ax.bar(x - 0.5 * w, e1a_rna, w, color=C_BLUE, label="CLDN18.1 Exon 1a RNA-seq")
    ax.bar(x + 0.5 * w, p2_cage, w, color=C_CORAL_LT, edgecolor=C_CORAL, lw=0.9, label="CLDN18.2 CAGE TSS (/4)")
    ax.bar(x + 1.5 * w, p1_cage, w, color=C_BLUE_LT, edgecolor=C_BLUE, lw=0.9, label="CLDN18.1 CAGE TSS (/4)")
    ax.set_xticks(x)
    ax.set_xticklabels(tlabels, fontsize=8.5)
    ax.set_ylabel("AlphaGenome signal")
    ax.grid(axis="y", alpha=0.45)
    ax.legend(frameon=False, ncol=2, fontsize=7.9, loc="upper right")

    save_fig(fig, "fig2_alphagenome_cldn18_switches.png")


# =============================================================================
# FIGURE 3: Wet-Lab Tahoe-100M MOA Enrichment & Tumor vs. Lung Safety
# =============================================================================
def make_fig3_wetlab() -> None:
    moa = pd.read_csv(RESULTS_DIR / "tahoe_moa_enrichment.csv")
    ranked = pd.read_csv(RESULTS_DIR / "tahoe_wetlab_ranked_cldn18_inducers.csv")
    exh = pd.read_parquet(RESULTS_DIR / "tahoe_wetlab_exhaustive_4lines.parquet")
    a549_med = (
        exh[(exh["Cell_Name_Vevo"] == "A549") & (exh["gene_name"] == "CLDN18") & (exh["n_cells_trt"] >= 200)]
        .groupby("drug")["log2FoldChange"]
        .median()
        .rename("a549_med_lfc")
    )
    ranked = ranked.merge(a549_med, on="drug", how="left")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.9), gridspec_kw={"width_ratios": [1.0, 1.32], "wspace": 0.30})

    # (a) MOA enrichment
    panel_tag(ax1, "a", x=-0.18, y=1.05)
    top_m = moa[~moa["moa"].isin(["unclear", "Other"])].sort_values("fisher_p").head(10).iloc[::-1]
    y = np.arange(len(top_m))
    cols = [C_CORAL if (r.fisher_p < 0.05 or r.mwu_p < 0.05) else "#B0BEC5" for r in top_m.itertuples()]
    ax1.barh(y, top_m["hit_rate_pct"], height=0.62, color=cols)
    for yi, r in enumerate(top_m.itertuples()):
        lbl = f" {int(r.n_sig_up)}/{int(r.n_tests)} | p={r.fisher_p:.4f}" if r.fisher_p < 0.05 else (
            f" {int(r.n_sig_up)}/{int(r.n_tests)} | MWU p={r.mwu_p:.3f}" if r.mwu_p < 0.05 else f" {int(r.n_sig_up)}/{int(r.n_tests)} | p={r.fisher_p:.2f}"
        )
        ax1.text(r.hit_rate_pct + 0.3, yi, lbl, va="center", fontsize=7.5,
                 fontweight="bold" if (r.fisher_p < 0.05 or r.mwu_p < 0.05) else "normal", color=C_DARK)
    ax1.set_yticks(y)
    ax1.set_yticklabels(top_m["moa"], fontsize=8.2)
    ax1.set_xlabel("Significant CLDN18 induction hit rate (%)")
    ax1.set_xlim(0, 26.5)
    ax1.grid(axis="x", alpha=0.45)

    # (b) Tumor max LFC vs Lung A549 median LFC
    panel_tag(ax2, "b", x=-0.10, y=1.05)
    df_s = ranked[ranked["a549_med_lfc"].notna() & (ranked["max_lfc"] > 0.7)].copy()
    ax2.axvspan(-2.3, 0.5, color=C_TEAL_LT, alpha=0.45, zorder=0)
    ax2.axvline(0.5, color=C_TEAL, ls="--", lw=1.0, zorder=1)
    ax2.text(-2.15, 4.18, "Lung-sparing zone (A549 median log2FC < 0.5)", color="#1B7A67", fontsize=7.6, fontweight="bold")

    sizes = np.clip(-np.log10(df_s["min_padj"].clip(lower=1e-25)), 1.5, 25) * 9.0
    is_fda = df_s["approved"].astype(str).str.lower().isin(["yes", "true"])
    ax2.scatter(df_s.loc[~is_fda, "a549_med_lfc"], df_s.loc[~is_fda, "max_lfc"],
                s=sizes[~is_fda], color="#94A3B8", alpha=0.55, edgecolors="white", lw=0.4, label="Investigational / tool")
    ax2.scatter(df_s.loc[is_fda, "a549_med_lfc"], df_s.loc[is_fda, "max_lfc"],
                s=sizes[is_fda], color=C_CORAL, alpha=0.88, edgecolors="white", lw=0.5, label="FDA / clinical approved")

    callouts = {
        "Bortezomib": (-0.65, 0.08),
        "Temsirolimus": (0.14, 0.25),
        "Ipatasertib": (-0.65, 0.12),
        "Belzutifan": (0.28, 0.14),
        "Mebendazole": (-0.62, 0.18),
        "Hydroxyfasudil": (0.18, 0.20),
        "Alpelisib": (0.18, -0.25),
        "4EGI-1": (-0.52, 0.22),
        "Sapanisertib": (-0.25, 0.28),
        "vincristine": (0.12, -0.24),
        "Irinotecan (hydrochloride)": (-0.75, -0.35),
    }
    for drug, (dx, dy) in callouts.items():
        m = df_s[df_s["drug"] == drug]
        if len(m):
            r = m.iloc[0]
            short = "Irinotecan (ref.)" if "Irinotecan" in drug else ("Vincristine" if drug == "vincristine" else drug)
            ax2.annotate(
                short,
                xy=(r["a549_med_lfc"], r["max_lfc"]),
                xytext=(r["a549_med_lfc"] + dx, r["max_lfc"] + dy),
                fontsize=7.3,
                fontweight="bold",
                color=C_DARK,
                arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.65),
            )
    ax2.set_xlabel("Lung safety control: A549 median CLDN18 log2FC (lower = safer)")
    ax2.set_ylabel("Max significant GI tumor CLDN18 log2FC")
    ax2.set_xlim(-2.25, 2.25)
    ax2.set_ylim(0.55, 4.45)
    ax2.grid(alpha=0.35)
    ax2.legend(frameon=False, loc="upper right", fontsize=7.8)

    save_fig(fig, "fig3_wetlab_discovery_landscape.png")


# =============================================================================
# FIGURE 4: Cross-Modal AlphaGenome TF Validation in Tahoe-100M
# =============================================================================
def make_fig4_tf_validation() -> None:
    df = pd.read_parquet(RESULTS_DIR / "tahoe_wetlab_exhaustive_4lines.parquet")
    tf_corr = pd.read_csv(RESULTS_DIR / "alphagenome_tf_wetlab_correlation.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9), gridspec_kw={"width_ratios": [1.38, 1.0], "wspace": 0.30})

    # (a) Lead-hit TF heatmap
    panel_tag(ax1, "a", x=-0.22, y=1.05)
    cases = [
        ("KATO III", "Bortezomib", 0.5, "KATO III | Bortezomib (0.5 µM)"),
        ("KATO III", "Hydroxyfasudil", 0.5, "KATO III | Hydroxyfasudil (0.5 µM)"),
        ("KATO III", "Belumosudil (mesylate)", 0.5, "KATO III | Belumosudil (0.5 µM)"),
        ("KATO III", "4EGI-1", 0.5, "KATO III | 4EGI-1 (0.5 µM)"),
        ("KATO III", "Ipatasertib", 0.5, "KATO III | Ipatasertib (0.5 µM)"),
        ("KATO III", "Alpelisib", 5.0, "KATO III | Alpelisib (5.0 µM)"),
        ("PANC-1", "Ipatasertib", 0.5, "PANC-1 | Ipatasertib (0.5 µM)"),
        ("PANC-1", "Belzutifan", 0.5, "PANC-1 | Belzutifan (0.5 µM)"),
        ("Hs 766T", "Harringtonine", 0.5, "Hs 766T | Harringtonine (0.5 µM)"),
        ("KATO III", "Irinotecan (hydrochloride)", 0.5, "KATO III | Irinotecan (0.5 µM, ref.)"),
    ]
    genes = ["CLDN18", "FOXA2", "HNF1B", "GATA6", "GATA4", "JUN", "KLF5", "HNF4A"]
    mat = np.full((len(cases), len(genes)), np.nan)
    ann = np.full((len(cases), len(genes)), "", dtype=object)

    for i, (line, drug, conc, _) in enumerate(cases):
        sub = df[(df["Cell_Name_Vevo"] == line) & (df["drug"] == drug) & (np.isclose(df["concentration"], conc))]
        # Select the exact plate corresponding to the primary CLDN18 perturbation replicate
        c_rows = sub[sub["gene_name"] == "CLDN18"].sort_values(["padj", "n_cells_trt"], ascending=[True, False])
        if len(c_rows):
            sub = sub[sub["plate"] == c_rows.iloc[0]["plate"]]
        for j, g in enumerate(genes):
            g_row = sub[sub["gene_name"] == g]
            if len(g_row):
                g_row = g_row.iloc[0]
                v = float(g_row["log2FoldChange"])
                p = g_row["padj"]
                mat[i, j] = v
                star = "*" if (pd.notna(p) and float(p) < 0.05) else ""
                ann[i, j] = f"{v:+.2f}{star}"

    sns.heatmap(
        mat, ax=ax1, cmap="RdBu_r", center=0, vmin=-2.0, vmax=2.5,
        annot=ann, fmt="", annot_kws={"size": 7.0},
        xticklabels=genes, yticklabels=[c[3] for c in cases],
        linewidths=0.6, linecolor="white",
        cbar_kws={"label": "Wet-lab log2FC (* padj < 0.05)", "shrink": 0.85},
    )
    ax1.tick_params(axis="x", labelsize=8.0)
    ax1.tick_params(axis="y", labelsize=7.7)

    # (b) Global KATO III TF Spearman rho (computed directly from exhaustive parquet)
    from scipy.stats import spearmanr

    panel_tag(ax2, "b", x=-0.16, y=1.05)
    kato = df[(df["Cell_Name_Vevo"] == "KATO III") & (df["n_cells_trt"] >= 200)]
    kpiv = kato.pivot_table(index=["plate", "drug", "concentration"], columns="gene_name", values="log2FoldChange", aggfunc="mean")
    k_rows = []
    for tf in ["FOXA2", "HNF1B", "JUN", "GATA6", "KLF5", "FOS", "FOXA1", "HNF4A", "GATA4", "HNF1A"]:
        if tf in kpiv.columns and "CLDN18" in kpiv.columns:
            pair = kpiv[["CLDN18", tf]].dropna()
            rho, pval = spearmanr(pair["CLDN18"], pair[tf])
            k_rows.append({"tf": tf, "spearman_rho": float(rho), "spearman_p": float(pval)})
    k = pd.DataFrame(k_rows).sort_values("spearman_rho", ascending=True)
    y = np.arange(len(k))
    cols = [C_CORAL if (r.spearman_p < 0.005 and r.spearman_rho > 0) else (C_BLUE if r.spearman_rho < 0 else "#CBD5E1") for r in k.itertuples()]
    ax2.barh(y, k["spearman_rho"], height=0.62, color=cols)
    ax2.axvline(0, color=C_DARK, lw=0.8)
    for yi, r in enumerate(k.itertuples()):
        p_txt = f"p={r.spearman_p:.1e}" if r.spearman_p < 0.001 else f"p={r.spearman_p:.3f}"
        if r.spearman_rho >= 0:
            ax2.text(r.spearman_rho + 0.006, yi, p_txt, va="center", ha="left", fontsize=7.4, color=C_DARK)
        else:
            ax2.text(r.spearman_rho - 0.006, yi, p_txt, va="center", ha="right", fontsize=7.4, color=C_DARK)
    ax2.set_yticks(y)
    ax2.set_yticklabels(k["tf"], fontsize=8.3, fontweight="bold")
    ax2.set_xlabel("Spearman ρ with wet-lab CLDN18 log2FC (KATO III, n=1,290)")
    ax2.set_xlim(-0.18, 0.275)
    ax2.grid(axis="x", alpha=0.45)

    save_fig(fig, "fig4_cross_modal_tf_validation.png")


# =============================================================================
# FIGURE 5: 1,099-Patient TCGA Multi-Omic & Purity-Adjusted Validation
# =============================================================================
def make_fig5_tcga() -> None:
    df = pd.read_parquet(DATA_DIR / "tcga_paad_stad_luad_patients.parquet")
    corr = pd.read_csv(RESULTS_DIR / "tcga_tf_cldn18_correlations.csv")
    subg = pd.read_csv(RESULTS_DIR / "tcga_patient_subgroups_summary.csv")
    pur = pd.read_csv(RESULTS_DIR / "tcga_purity_controlled_stats.csv")

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.8))
    fig.subplots_adjust(hspace=0.42, wspace=0.44)

    # (a) Tissue-specific TF & pathway Spearman rho (with purity-adjusted diamond markers!)
    ax = axes[0, 0]
    panel_tag(ax, "a", x=-0.12, y=1.06)
    feats = ["GATA4", "GATA6", "HNF1B", "FOXA2", "KLF5", "NKX2-1", "EPAS1", "ROCK2", "MTOR", "CLDN18_meth_beta"]
    labels = ["GATA4", "GATA6", "HNF1B", "FOXA2", "KLF5", "NKX2-1\n(Lung)", "EPAS1\n(HIF-2a)", "ROCK2", "MTOR", "DNA\nMeth"]
    piv = corr[corr["feature"].isin(feats)].pivot(index="feature", columns="cancer", values="spearman_rho").reindex(feats)
    x = np.arange(len(feats))
    w = 0.26
    ax.bar(x - w, piv["PAAD"], width=w, color=C_CORAL, label="PAAD (n=177)")
    ax.bar(x, piv["STAD"], width=w, color=C_VIOLET, label="STAD (n=412)")
    ax.bar(x + w, piv["LUAD"], width=w, color=C_TEAL, label="LUAD lung ctrl (n=510)")

    # Overlay purity-adjusted partial Spearman diamonds for key features
    pur_map = {(r.cancer, r.feature.replace("_log2", "")): r.purity_adj_rho for r in pur.itertuples()}
    first_dot = True
    for i, f in enumerate(feats):
        for dx, canc in [(-w, "PAAD"), (0, "STAD"), (w, "LUAD")]:
            key = (canc, f)
            if key in pur_map:
                ax.scatter(
                    i + dx, pur_map[key], marker="D", s=18, color="white", edgecolors=C_DARK, lw=0.85, zorder=5,
                    label="Purity-adjusted ρ" if first_dot else None,
                )
                first_dot = False

    ax.axhline(0, color=C_DARK, lw=0.8)
    ax.axvline(5.5, color="#94A3B8", ls="--", lw=0.85)
    ax.text(2.5, 0.65, "AlphaGenome TF code", ha="center", fontsize=7.8, fontweight="bold", color=C_SLATE)
    ax.text(7.5, 0.65, "Targets & methylation", ha="center", fontsize=7.8, fontweight="bold", color=C_SLATE)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.4)
    ax.set_ylim(-0.80, 0.74)
    ax.set_ylabel("Spearman ρ with CLDN18 mRNA")
    ax.grid(axis="y", alpha=0.4)
    ax.legend(frameon=False, fontsize=7.4, loc="lower left", ncol=2)

    # (b) Real human patient stratification
    ax = axes[0, 1]
    panel_tag(ax, "b", x=-0.16, y=1.06)
    s35 = subg[(subg["eligible_cutoff_pct"] == 35) & (subg["cancer"].isin(["PAAD", "STAD"]))].set_index("cancer").loc[["PAAD", "STAD"]]
    cats = ["TCGA-PAAD\n(n=177)", "TCGA-STAD\n(n=412)"]
    hi = s35["pct_high_eligible"].values
    lp = s35["pct_all_low_poised"].values
    lnp = s35["pct_all_low_nonpoised"].values
    y_pos = np.arange(len(cats))
    ax.barh(y_pos, hi, height=0.48, color=C_BLUE, label="CLDN18-high (currently eligible, 35%)")
    ax.barh(y_pos, lp, left=hi, height=0.48, color=C_AMBER, label="CLDN18-low + GI-TF poised (targetable, 25–28%)")
    ax.barh(y_pos, lnp, left=hi + lp, height=0.48, color="#CBD5E1", label="CLDN18-low + non-poised (37–40%)")
    for i in range(len(cats)):
        ax.text(hi[i] / 2, y_pos[i], f"{hi[i]:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=9.2)
        ax.text(hi[i] + lp[i] / 2, y_pos[i], f"{lp[i]:.1f}%\n(poised)", ha="center", va="center", color=C_DARK, fontweight="bold", fontsize=8.4)
        ax.text(hi[i] + lp[i] + lnp[i] / 2, y_pos[i], f"{lnp[i]:.1f}%", ha="center", va="center", color=C_DARK, fontweight="bold", fontsize=8.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(cats, fontweight="bold", fontsize=8.6)
    ax.set_ylim(-0.55, 1.95)
    ax.set_xlim(0, 102)
    ax.set_xlabel("Proportion of human tumors (%)")
    ax.legend(frameon=False, fontsize=7.8, loc="upper left")

    # (c) TCGA-PAAD scatter colored by HM450 DNA methylation
    ax = axes[1, 0]
    panel_tag(ax, "c", x=-0.12, y=1.06)
    paad = df[df["cancer"] == "PAAD"].copy()
    sc = ax.scatter(
        paad["gi4_tf_score"],
        paad["CLDN18_log2"],
        c=paad["CLDN18_meth_beta"],
        cmap="RdYlBu_r",
        vmin=0.35,
        vmax=1.0,
        s=28,
        alpha=0.88,
        edgecolors="#334155",
        linewidths=0.3,
    )
    q65_paad = paad["CLDN18_log2"].quantile(0.65)
    ax.axhline(q65_paad, color=C_BLUE, ls="--", lw=1.1)
    ax.axvline(0.0, color=C_AMBER, ls=":", lw=1.1)
    ax.text(-3.55, q65_paad + 0.42, "Eligibility threshold (top 35%)", fontsize=7.6, color=C_BLUE, fontweight="bold", ha="left")
    ax.text(0.15, 2.2, "Targetable\nlow-poised\n(24.9%)", fontsize=7.8, color="#9A6012", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.3", facecolor=C_AMBER_LT, edgecolor=C_AMBER, alpha=0.92))
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, shrink=0.86)
    cbar.set_label("CLDN18 HM450 methylation (β)", fontsize=8.0)
    ax.set_xlabel("GI-4 pioneer TF score (GATA4+GATA6+HNF1B+FOXA2 z)")
    ax.set_ylabel("CLDN18 mRNA, log2(RSEM + 1)")
    ax.grid(alpha=0.35)

    # (d) Organ-specific drug target elevation (Cohen's d: Low-Poised vs High)
    ax = axes[1, 1]
    panel_tag(ax, "d", x=-0.22, y=1.06)
    paad_lp = df[(df["cancer"] == "PAAD") & (df["patient_group"] == "CLDN18_Low_Poised_Targetable")]
    paad_hi = df[(df["cancer"] == "PAAD") & (df["patient_group"] == "CLDN18_High_Eligible")]
    stad_lp = df[(df["cancer"] == "STAD") & (df["patient_group"] == "CLDN18_Low_Poised_Targetable")]
    stad_hi = df[(df["cancer"] == "STAD") & (df["patient_group"] == "CLDN18_High_Eligible")]
    luad_lp = df[(df["cancer"] == "LUAD") & (df["patient_group"] == "CLDN18_Low_Poised_Targetable")]
    luad_hi = df[(df["cancer"] == "LUAD") & (df["patient_group"] == "CLDN18_High_Eligible")]

    def cohen_d(a: pd.Series, b: pd.Series) -> float:
        s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
        return float((a.mean() - b.mean()) / s)

    comp_labels = [
        "PAAD: EPAS1\n(Belzutifan; p=3.4e-4)",
        "LUAD: EPAS1\n(Opposite sign; p=1.4e-3)",
        "PAAD: MTOR\n(mTORi; p=2.6e-3)",
        "STAD: ROCK2\n(ROCKi; p=3.9e-3*)",
        "LUAD: ROCK2\n(Lung neutral; p=0.23)",
    ]
    vals = [
        cohen_d(paad_lp["EPAS1_log2"], paad_hi["EPAS1_log2"]),
        cohen_d(luad_lp["EPAS1_log2"], luad_hi["EPAS1_log2"]),
        cohen_d(paad_lp["MTOR_log2"], paad_hi["MTOR_log2"]),
        cohen_d(stad_lp["ROCK2_log2"], stad_hi["ROCK2_log2"]),
        cohen_d(luad_lp["ROCK2_log2"], luad_hi["ROCK2_log2"]),
    ]
    bar_cols = [C_CORAL, C_TEAL, C_AMBER, C_VIOLET, "#B0BEC5"]
    y_c = np.arange(len(comp_labels))[::-1]
    ax.barh(y_c, vals, height=0.54, color=bar_cols)
    ax.axvline(0, color=C_DARK, lw=0.85)
    for yv, v in zip(y_c, vals):
        ax.text(v + (0.04 if v >= 0 else -0.04), yv, f"d = {v:+.2f}", va="center",
                ha="left" if v >= 0 else "right", fontweight="bold", fontsize=8.2, color=C_DARK)
    ax.set_yticks(y_c)
    ax.set_yticklabels(comp_labels, fontsize=7.8)
    ax.set_xlim(-0.78, 0.90)
    ax.set_xlabel("Effect size (Cohen's d: CLDN18-low poised vs. CLDN18-high)")
    ax.grid(axis="x", alpha=0.4)

    save_fig(fig, "fig5_tcga_patient_validation.png")


# =============================================================================
# FIGURE 6: External CPTAC-PDAC Mass-Spec Protein & UCSC Xena Isoform Proof
# =============================================================================
def make_fig6_cptac_and_isoforms() -> None:
    cptac = pd.read_parquet(DATA_DIR / "cptac_pdac_protein_rna.parquet")
    tcga = pd.read_parquet(DATA_DIR / "tcga_paad_stad_luad_patients.parquet")
    iso_corr = pd.read_csv(RESULTS_DIR / "tcga_xena_isoform_correlations.csv")

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.6))
    fig.subplots_adjust(hspace=0.44, wspace=0.38)

    # (a) UCSC Xena TOIL true isoform fraction (CLDN18.2 Exon 1b vs CLDN18.1 Exon 1a)
    ax = axes[0, 0]
    panel_tag(ax, "a", x=-0.14, y=1.06)
    cancers = ["PAAD", "STAD", "LUAD"]
    clabels = ["TCGA-PAAD\n(n=149 expr.)", "TCGA-STAD\n(n=367 expr.)", "TCGA-LUAD\n(n=330 expr.)"]
    frac_2, frac_1 = [], []
    for c in cancers:
        sub = tcga[(tcga["cancer"] == c) & ((tcga["CLDN18_2_tpm"] + tcga["CLDN18_1_tpm"]) >= 1.0)]
        f2 = float(sub["CLDN18_2_frac"].median() * 100.0)
        frac_2.append(f2)
        frac_1.append(100.0 - f2)
    y = np.arange(len(cancers))
    ax.barh(y, frac_2, height=0.52, color=C_CORAL, label="CLDN18.2 (ENST00000343735.8, Exon 1b)")
    ax.barh(y, frac_1, left=frac_2, height=0.52, color=C_BLUE, label="CLDN18.1 (ENST00000183605.9, Exon 1a)")
    for i in range(len(cancers)):
        if frac_2[i] > 15:
            ax.text(frac_2[i] / 2, y[i], f"{frac_2[i]:.2f}% CLDN18.2", ha="center", va="center", color="white", fontweight="bold", fontsize=8.5)
        else:
            ax.text(frac_2[i] + frac_1[i] / 2, y[i], f"{frac_1[i]:.2f}% CLDN18.1", ha="center", va="center", color="white", fontweight="bold", fontsize=8.5)
    ax.set_yticks(y)
    ax.set_yticklabels(clabels, fontweight="bold", fontsize=8.3)
    ax.set_xlim(0, 102)
    ax.set_ylim(-0.55, 2.95)
    ax.set_xlabel("Median transcript isoform share (%) in expressed tumors (TPM ≥ 1)")
    ax.legend(frameon=False, fontsize=7.6, loc="upper left")

    # (b) Isoform-specific purity-adjusted correlations in LUAD vs PAAD/STAD
    ax = axes[0, 1]
    panel_tag(ax, "b", x=-0.18, y=1.06)
    items = [
        ("PAAD", "CLDN18.2_Exon1b", "gi4_tf_score", "PAAD: GI-4 -> CLDN18.2\n(p=8.4e-12)", C_CORAL),
        ("STAD", "CLDN18.2_Exon1b", "gi4_tf_score", "STAD: GI-4 -> CLDN18.2\n(p=8.9e-26)", C_VIOLET),
        ("STAD", "CLDN18.2_Exon1b", "ROCK2_log2", "STAD: ROCK2 -> CLDN18.2\n(p=7.6e-4)", C_VIOLET),
        ("LUAD", "CLDN18.1_Exon1a", "NKX2-1_log2", "LUAD: NKX2-1 -> CLDN18.1\n(p=7.3e-5)", C_BLUE),
        ("LUAD", "CLDN18.2_Exon1b", "NKX2-1_log2", "LUAD: NKX2-1 -> CLDN18.2\n(p=0.64, ns)", "#B0BEC5"),
        ("LUAD", "CLDN18.1_Exon1a", "EPAS1_log2", "LUAD: EPAS1 -> CLDN18.1\n(p=1.2e-13)", C_TEAL),
    ]
    vals, lbls, cols = [], [], []
    for c, iso, feat, lbl, col in items:
        r = iso_corr[(iso_corr["cancer"] == c) & (iso_corr["isoform"] == iso) & (iso_corr["feature"] == feat)].iloc[0]
        vals.append(float(r["purity_adj_rho"]))
        lbls.append(lbl)
        cols.append(col)
    y2 = np.arange(len(items))[::-1]
    ax.barh(y2, vals, height=0.58, color=cols)
    ax.axvline(0, color=C_DARK, lw=0.8)
    for yi, v in zip(y2, vals):
        ax.text(v + (0.015 if v >= 0 else -0.015), yi, f"{v:+.2f}", va="center",
                ha="left" if v >= 0 else "right", fontsize=8.0, fontweight="bold", color=C_DARK)
    ax.set_yticks(y2)
    ax.set_yticklabels(lbls, fontsize=7.6)
    ax.set_xlim(-0.28, 0.62)
    ax.set_xlabel("Purity-adjusted partial Spearman ρ (isoform-resolved)")
    ax.grid(axis="x", alpha=0.4)

    # (c) External CPTAC-PDAC (n=140): CLDN18 RNA vs Mass-Spec CLDN18 Protein
    ax = axes[1, 0]
    panel_tag(ax, "c", x=-0.14, y=1.06)
    sub_c = cptac[["RNA_CLDN18", "PROT_CLDN18", "GI4_RNA"]].dropna()
    sc = ax.scatter(
        sub_c["RNA_CLDN18"], sub_c["PROT_CLDN18"],
        c=sub_c["GI4_RNA"], cmap="coolwarm", vmin=-1.5, vmax=1.5,
        s=30, alpha=0.88, edgecolors="#334155", lw=0.3,
    )
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, shrink=0.86)
    cbar.set_label("GI-4 TF score (z)", fontsize=7.8)
    ax.text(0.05, 0.90, "CPTAC-PDAC (n=140)\nPurity-adj ρ = +0.873\np = 6.6×10⁻⁴⁵",
            transform=ax.transAxes, fontsize=8.0, fontweight="bold", color=C_DARK, va="top",
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#CBD5E1"))
    ax.set_xlabel("CLDN18 mRNA, log2(RSEM-UQ)")
    ax.set_ylabel("CLDN18 mass-spec protein abundance")
    ax.grid(alpha=0.35)

    # (d) External CPTAC-PDAC (n=140): GI-4 TF Score vs Mass-Spec CLDN18 Protein + EPIC Methylation
    ax = axes[1, 1]
    panel_tag(ax, "d", x=-0.16, y=1.06)
    ext = pd.read_csv(RESULTS_DIR / "external_cohort_validation.csv")
    c_prot = ext[(ext["cohort"] == "CPTAC_PDAC_2021") & (ext["target"] == "CLDN18_MassSpec_Protein")]
    show = [
        ("GI4_TF_Score_RNA", "GI-4 TF score (RNA)"),
        ("GATA6_RNA", "GATA6 (RNA)"),
        ("FOXA2_RNA", "FOXA2 (RNA)"),
        ("HNF1B_RNA", "HNF1B (RNA)"),
        ("GATA6_Protein", "GATA6 (MS protein, n=90)"),
        ("FOXA2_Protein", "FOXA2 (MS protein, n=90)"),
        ("NKX2-1_RNA_LungCtrl", "NKX2-1 (lung ctrl, ns)"),
        ("CLDN18_EPIC_Methylation", "CLDN18 EPIC methylation"),
    ]
    p_vals, p_lbls, p_cols, p_txts = [], [], [], []
    for fkey, flbl in show:
        r = c_prot[c_prot["feature"] == fkey].iloc[0]
        rv = float(r["purity_adj_rho"])
        pv = float(r["purity_adj_p"])
        p_vals.append(rv)
        p_lbls.append(flbl)
        p_cols.append(C_CORAL if (rv > 0 and pv < 0.05) else (C_BLUE if (rv < 0 and pv < 0.05) else "#B0BEC5"))
        p_txts.append(f"p={pv:.1e}" if pv < 0.001 else f"p={pv:.3f}")
    y3 = np.arange(len(show))[::-1]
    ax.barh(y3, p_vals, height=0.58, color=p_cols)
    ax.axvline(0, color=C_DARK, lw=0.8)
    for yi, v, pt in zip(y3, p_vals, p_txts):
        ax.text(v + (0.02 if v >= 0 else -0.02), yi, f"{v:+.2f} ({pt})", va="center",
                ha="left" if v >= 0 else "right", fontsize=7.4, color=C_DARK)
    ax.set_yticks(y3)
    ax.set_yticklabels(p_lbls, fontsize=7.8)
    ax.set_xlim(-0.96, 0.96)
    ax.set_xlabel("Purity-adjusted ρ with mass-spec CLDN18 protein (CPTAC-PDAC)")
    ax.grid(axis="x", alpha=0.4)

    save_fig(fig, "fig6_cptac_and_isoforms.png")


# =============================================================================
# FIGURE 7: CellGemma Visibility Limit vs. Zero-Shot Analog Twin Matching
# =============================================================================
def make_fig7_cellgemma() -> None:
    base = pd.read_csv(RESULTS_DIR / "poised_dmso_baselines_summary.csv")
    twins = pd.read_csv(RESULTS_DIR / "cellgemma_unseen_analog_twins.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.7), gridspec_kw={"wspace": 0.46})

    # (a) Abundance rank vs CellGemma top-1,000 Source: cutoff
    panel_tag(ax1, "a", x=-0.16, y=1.06)
    lines_df = base[base["cldn18_rank"] > 0].sort_values("cldn18_rank")
    y = np.arange(len(lines_df))
    cols = [C_VIOLET if o == "Gastric" else (C_CORAL if o == "Pancreas" else C_TEAL) for o in lines_df["organ"]]
    ax1.barh(y, lines_df["cldn18_rank"], height=0.52, color=cols)
    ax1.axvline(1000, color="#B91C1C", ls="--", lw=1.5)
    ax1.axvspan(0, 1000, color=C_CORAL_LT, alpha=0.55)
    ax1.annotate(
        "CellGemma top-1,000\nSource: cutoff\n(CLDN18 AUC=0.500;\n0/600 +CLDN18)",
        xy=(1000, -0.25),
        xytext=(12000, 0.08),
        ha="left", va="center",
        color="#991B1B", fontsize=7.2, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#FEF2F2", edgecolor="#DC2626", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.1, connectionstyle="arc3,rad=-0.15"),
    )
    for yi, row in enumerate(lines_df.itertuples(index=False)):
        ax1.text(row.cldn18_rank + 240, yi, f"Rank #{int(row.cldn18_rank):,}\n(expr={row.CLDN18:.4f})",
                 va="center", fontsize=7.6, fontweight="bold", color=C_DARK)
    ax1.set_yticks(y)
    ax1.set_yticklabels([f"{r.cell_line}\n({r.organ})" for r in lines_df.itertuples(index=False)], fontweight="bold", fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 20500)
    ax1.set_xlabel("Baseline CLDN18 rank in Tahoe-100M DMSO (of 19,593 genes)")
    ax1.grid(axis="x", alpha=0.4)

    # (b) Zero-shot unseen FDA analog twin recovery
    panel_tag(ax2, "b", x=-0.24, y=1.06)
    unseen_twins = twins[~twins["in_tahoe"]].drop_duplicates("analog_drug").sort_values("percentile", ascending=True)
    y2 = np.arange(len(unseen_twins))
    bar_cols = [C_BLUE if p >= 90 else "#B0BEC5" for p in unseen_twins["percentile"]]
    ax2.barh(y2, unseen_twins["percentile"], height=0.54, color=bar_cols)
    ax2.axvline(90, color=C_TEAL, ls="--", lw=1.1)
    ax2.text(91.2, 0.20, "Top-10%\ntwin match", color="#1B7A67", fontsize=7.5, fontweight="bold")
    for yi, row in enumerate(unseen_twins.itertuples(index=False)):
        ax2.text(
            min(row.percentile + 1.8, 102), yi,
            f"#{int(row.rank_among_59_drugs)}/59 ({row.percentile:.1f}%)\nJ={row.jaccard_top15_up:.2f}",
            va="center", fontsize=7.8,
            fontweight="bold" if row.percentile >= 90 else "normal",
            color=C_DARK,
        )
    ax2.set_yticks(y2)
    ax2.set_yticklabels(
        [f"{r.analog_drug.replace(' Mepesuccinate', '')}\n↔ {r.wetlab_twin}" for r in unseen_twins.itertuples(index=False)],
        fontsize=8.0, fontweight="bold",
    )
    ax2.set_xlim(0, 125)
    ax2.set_xlabel("Transcriptome similarity percentile to exact wet-lab twin (59 drugs)")
    ax2.grid(axis="x", alpha=0.4)

    save_fig(fig, "fig7_cellgemma_audit_and_twins.png")


def main() -> None:
    make_fig1_overview()
    make_fig2_alphagenome()
    make_fig3_wetlab()
    make_fig4_tf_validation()
    make_fig5_tcga()
    make_fig6_cptac_and_isoforms()
    make_fig7_cellgemma()


if __name__ == "__main__":
    main()
