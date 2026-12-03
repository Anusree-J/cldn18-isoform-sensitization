"""Step 10: Generate Figures 4 (TCGA tumor validation) and 5 (CellGemma audit)."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 220,
    }
)


def make_fig4_tcga() -> Path:
    df = pd.read_parquet(DATA_DIR / "tcga_paad_stad_luad_patients.parquet")
    corr = pd.read_csv(RESULTS_DIR / "tcga_tf_cldn18_correlations.csv")
    subg = pd.read_csv(RESULTS_DIR / "tcga_patient_subgroups_summary.csv")

    fig, axes = plt.subplots(2, 2, figsize=(13.8, 10.2))
    fig.subplots_adjust(hspace=0.42, wspace=0.30, top=0.90, bottom=0.07, left=0.07, right=0.97)
    fig.suptitle(
        "Figure 4. Real Human Tumor Validation Across 1,099 TCGA Patients (PAAD, STAD, LUAD)",
        fontsize=13.5,
        fontweight="bold",
        y=0.965,
    )

    # Panel A: Tissue-specific TF & Pathway Spearman rho heatmap/grouped bars (PAAD vs STAD vs LUAD)
    ax = axes[0, 0]
    feats = ["GATA4", "GATA6", "HNF1B", "FOXA2", "KLF5", "NKX2-1", "EPAS1", "ROCK2", "MTOR", "CLDN18_meth_beta"]
    labels = ["GATA4\n(GI TF)", "GATA6\n(GI TF)", "HNF1B\n(GI TF)", "FOXA2\n(GI TF)", "KLF5\n(GI TF)",
              "NKX2-1\n(Lung TF)", "EPAS1\n(HIF-2a)", "ROCK2\n(ROCKi)", "MTOR\n(mTORi)", "CLDN18\nDNA Meth"]
    piv = corr[corr["feature"].isin(feats)].pivot(index="feature", columns="cancer", values="spearman_rho").reindex(feats)
    x = np.arange(len(feats))
    w = 0.26
    c_paad, c_stad, c_luad = "#D95F02", "#7570B3", "#1B9E77"
    ax.bar(x - w, piv["PAAD"], width=w, color=c_paad, label="PAAD (Pancreas, n=177)", edgecolor="white", linewidth=0.5)
    ax.bar(x, piv["STAD"], width=w, color=c_stad, label="STAD (Gastric, n=412)", edgecolor="white", linewidth=0.5)
    ax.bar(x + w, piv["LUAD"], width=w, color=c_luad, label="LUAD (Lung ctrl, n=510)", edgecolor="white", linewidth=0.5)
    ax.axhline(0, color="#333333", linewidth=0.9)
    ax.axvline(5.5, color="#888888", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.text(2.5, 0.64, "AlphaGenome TF Code", ha="center", fontsize=8.5, fontweight="bold", color="#444444")
    ax.text(7.5, 0.64, "Drug Targets & Epigenetics", ha="center", fontsize=8.5, fontweight="bold", color="#444444")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylim(-0.82, 0.72)
    ax.set_ylabel("Spearman ρ with CLDN18 mRNA")
    ax.set_title("A. TF Grammar & Opposite-Sign Drug Targets (GI vs. Lung)")
    ax.legend(frameon=False, fontsize=8, loc="lower left")

    # Panel B: Real Human Patient Stratification (Stacked Bar: Eligible vs Low-Poised vs Non-Poised)
    ax = axes[0, 1]
    s35 = subg[(subg["eligible_cutoff_pct"] == 35) & (subg["cancer"].isin(["PAAD", "STAD"]))].set_index("cancer").loc[["PAAD", "STAD"]]
    cats = ["TCGA-PAAD\n(Pancreas, n=177)", "TCGA-STAD\n(Gastric, n=412)"]
    hi = s35["pct_high_eligible"].values
    lp = s35["pct_all_low_poised"].values
    lnp = s35["pct_all_low_nonpoised"].values
    y_pos = np.arange(len(cats))
    b1 = ax.barh(y_pos, hi, height=0.52, color="#2B8CBE", label="CLDN18-High (Already Eligible, ~35%)")
    b2 = ax.barh(y_pos, lp, left=hi, height=0.52, color="#F39C12", label="CLDN18-Low + GI-TF Poised (Targetable, ~25%)")
    b3 = ax.barh(y_pos, lnp, left=hi + lp, height=0.52, color="#BDC3C7", label="CLDN18-Low + Non-Poised / Basal (~35–40%)")
    for i in range(len(cats)):
        ax.text(hi[i] / 2, y_pos[i], f"{hi[i]:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=10)
        ax.text(hi[i] + lp[i] / 2, y_pos[i], f"{lp[i]:.1f}%\n(Poised)", ha="center", va="center", color="#1A1A1A", fontweight="bold", fontsize=9)
        ax.text(hi[i] + lp[i] + lnp[i] / 2, y_pos[i], f"{lnp[i]:.1f}%", ha="center", va="center", color="#2C3E50", fontweight="bold", fontsize=9.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(cats, fontweight="bold")
    ax.set_ylim(-0.55, 1.95)
    ax.set_xlim(0, 102)
    ax.set_xlabel("% of Human Patients")
    ax.set_title("B. Actionable CLDN18-Low Poised Subgroup (~25–28% of All Patients)")
    ax.legend(frameon=False, fontsize=8.3, loc="upper left", ncol=1)

    # Panel C: PAAD Scatter — GI-4 TF Score vs CLDN18 colored by DNA Methylation
    ax = axes[1, 0]
    paad = df[df["cancer"] == "PAAD"].copy()
    for g in ["GATA4", "GATA6", "HNF1B", "FOXA2"]:
        paad[f"{g}_z"] = (paad[f"{g}_log2"] - paad[f"{g}_log2"].mean()) / paad[f"{g}_log2"].std(ddof=0)
    paad["gi4_score"] = paad[["GATA4_z", "GATA6_z", "HNF1B_z", "FOXA2_z"]].mean(axis=1)
    sc = ax.scatter(
        paad["gi4_score"],
        paad["CLDN18_log2"],
        c=paad["CLDN18_meth_beta"],
        cmap="RdYlBu_r",
        vmin=0.35,
        vmax=1.0,
        s=34,
        alpha=0.88,
        edgecolors="#222222",
        linewidths=0.35,
    )
    q65_paad = paad["CLDN18_log2"].quantile(0.65)
    ax.axhline(q65_paad, color="#2B8CBE", linestyle="--", linewidth=1.2)
    ax.axvline(0.0, color="#F39C12", linestyle=":", linewidth=1.2)
    ax.text(-3.55, q65_paad + 0.45, "Clinical Eligibility Threshold (Top 35%)", fontsize=8.1, color="#2B8CBE", fontweight="bold", ha="left")
    ax.text(0.15, 2.3, "Targetable\nLow-Poised\n(24.9%)", fontsize=8.5, color="#B9770E", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#FEF9E7", edgecolor="#F39C12", alpha=0.9))
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, shrink=0.88)
    cbar.set_label("CLDN18 DNA Methylation (β)", fontsize=8.5)
    ax.set_xlabel("GI-4 Pioneer TF Score (GATA4 + GATA6 + HNF1B + FOXA2 z)")
    ax.set_ylabel("CLDN18 mRNA, log2(RSEM + 1)")
    ax.set_title("C. TCGA-PAAD: GI-4 TFs (ρ=+0.61, p=3.6e-19) & Methylation Gate")

    # Panel D: Organ-Specific Drug Target Elevation in CLDN18-Low Poised vs CLDN18-High
    ax = axes[1, 1]
    paad_lp = df[(df["cancer"] == "PAAD") & (df["patient_group"] == "CLDN18_Low_Poised_Targetable")]
    paad_hi = df[(df["cancer"] == "PAAD") & (df["patient_group"] == "CLDN18_High_Eligible")]
    stad_lp = df[(df["cancer"] == "STAD") & (df["patient_group"] == "CLDN18_Low_Poised_Targetable")]
    stad_hi = df[(df["cancer"] == "STAD") & (df["patient_group"] == "CLDN18_High_Eligible")]
    luad_lp = df[(df["cancer"] == "LUAD") & (df["patient_group"] == "CLDN18_Low_Poised_Targetable")]
    luad_hi = df[(df["cancer"] == "LUAD") & (df["patient_group"] == "CLDN18_High_Eligible")]

    # Plot standardized mean difference (Low-Poised minus High) for each organ-matched target
    comp_labels = [
        "PAAD: EPAS1\n(Belzutifan target)\np = 3.4e-4",
        "LUAD (Lung): EPAS1\n(Opposite sign)\np = 1.4e-3",
        "PAAD: MTOR\n(Temsir./Sapan.)\np = 2.6e-3",
        "STAD: ROCK2\n(Belumos./Hydrox.)\np = 3.9e-3",
        "LUAD (Lung): ROCK2\n(Lung-neutral)\np = 0.23 (ns)",
    ]
    def cohen_d(a, b):
        s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
        return float((a.mean() - b.mean()) / s)

    vals = [
        cohen_d(paad_lp["EPAS1_log2"], paad_hi["EPAS1_log2"]),
        cohen_d(luad_lp["EPAS1_log2"], luad_hi["EPAS1_log2"]),
        cohen_d(paad_lp["MTOR_log2"], paad_hi["MTOR_log2"]),
        cohen_d(stad_lp["ROCK2_log2"], stad_hi["ROCK2_log2"]),
        cohen_d(luad_lp["ROCK2_log2"], luad_hi["ROCK2_log2"]),
    ]
    colors = ["#D95F02", "#1B9E77", "#E67E22", "#7570B3", "#95A5A6"]
    y_c = np.arange(len(comp_labels))[::-1]
    ax.barh(y_c, vals, height=0.56, color=colors, edgecolor="#222222", linewidth=0.5)
    ax.axvline(0, color="#333333", linewidth=1.0)
    for yv, v in zip(y_c, vals):
        offset = 0.04 if v >= 0 else -0.04
        ha = "left" if v >= 0 else "right"
        ax.text(v + offset, yv, f"d = {v:+.2f}", va="center", ha=ha, fontweight="bold", fontsize=8.8)
    ax.set_yticks(y_c)
    ax.set_yticklabels(comp_labels, fontsize=8.3)
    ax.set_xlim(-0.78, 0.92)
    ax.set_xlabel("Effect Size (Cohen's d: CLDN18-Low Poised vs. CLDN18-High)")
    ax.set_title("D. Drug Targets Are Elevated in Poised GI Tumors, Not Lung")

    out_path = RESULTS_DIR / "fig4_tcga_patient_validation.png"
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    return out_path


def make_fig5_cellgemma() -> Path:
    base = pd.read_csv(RESULTS_DIR / "poised_dmso_baselines_summary.csv")
    twins = pd.read_csv(RESULTS_DIR / "cellgemma_unseen_analog_twins.csv")
    summary = pd.read_csv(RESULTS_DIR / "cellgemma_poised_summary.csv")

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.4))
    fig.subplots_adjust(wspace=0.42, top=0.83, bottom=0.14, left=0.09, right=0.97)
    fig.suptitle(
        "Figure 5. CellGemma (google/cellgemma-e4b) Poised-Baseline Audit: Visibility Limit vs. Zero-Shot Twin Matching",
        fontsize=12.5,
        fontweight="bold",
        y=0.95,
    )

    # Panel A: Why CellGemma is blind to direct CLDN18 (rank #6,457 - #12,250 vs top-1,000 cutoff)
    ax = axes[0]
    lines_df = base[base["cldn18_rank"] > 0].sort_values("cldn18_rank")
    y = np.arange(len(lines_df))
    colors = ["#7570B3" if o == "Gastric" else ("#D95F02" if o == "Pancreas" else "#1B9E77") for o in lines_df["organ"]]
    ax.barh(y, lines_df["cldn18_rank"], height=0.52, color=colors, edgecolor="#222222", linewidth=0.6)
    ax.axvline(1000, color="#C0392B", linestyle="--", linewidth=1.8)
    ax.axvspan(0, 1000, color="#FADBD8", alpha=0.55)
    ax.annotate(
        "CellGemma 'Source:'\nTop-1,000 Cutoff\n(Direct CLDN18 AUC=0.500,\n0/600 +CLDN18 tokens)",
        xy=(1000, -0.22),
        xytext=(10600, 0.05),
        ha="left",
        va="center",
        color="#922B21",
        fontsize=8.1,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FDEDEC", edgecolor="#C0392B", alpha=0.96),
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.4, connectionstyle="arc3,rad=-0.12"),
    )
    for yi, row in enumerate(lines_df.itertuples(index=False)):
        ax.text(row.cldn18_rank + 220, yi, f"Rank #{int(row.cldn18_rank):,}\n(expr={row.CLDN18:.4f})", va="center", fontsize=8.3, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.cell_line}\n({r.organ})" for r in lines_df.itertuples(index=False)], fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 17800)
    ax.set_xlabel("Baseline CLDN18 Abundance Rank in Tahoe-100M DMSO (out of 19,593 genes)")
    ax.set_title("A. Structural Blind Spot: CLDN18 Ranks Below Top-1,000 Input")

    # Panel B: Zero-Shot SMILES-to-Transcriptome Twin Matching (Percentile among 59 drugs)
    ax = axes[1]
    unseen_twins = twins[~twins["in_tahoe"]].drop_duplicates("analog_drug").sort_values("percentile", ascending=True)
    y2 = np.arange(len(unseen_twins))
    bar_cols = ["#2E86C1" if p >= 90 else "#95A5A6" for p in unseen_twins["percentile"]]
    ax.barh(y2, unseen_twins["percentile"], height=0.55, color=bar_cols, edgecolor="#222222", linewidth=0.6)
    ax.axvline(90, color="#1E8449", linestyle="--", linewidth=1.2)
    ax.text(90.8, 0.25, "Top-10% Zero-Shot\nTwin Recovery", color="#1E8449", fontsize=8.2, fontweight="bold")
    for yi, row in enumerate(unseen_twins.itertuples(index=False)):
        ax.text(
            min(row.percentile + 1.5, 102),
            yi,
            f"#{int(row.rank_among_59_drugs)}/59 ({row.percentile:.1f}%)\nJ={row.jaccard_top15_up:.2f}",
            va="center",
            fontsize=8.3,
            fontweight="bold" if row.percentile >= 90 else "normal",
        )
    ax.set_yticks(y2)
    ax.set_yticklabels(
        [f"{r.analog_drug}\n↔ {r.wetlab_twin}" for r in unseen_twins.itertuples(index=False)],
        fontsize=8.6,
        fontweight="bold",
    )
    ax.set_xlim(0, 124)
    ax.set_xlabel("Transcriptomic Similarity Percentile to Exact Wet-Lab Twin (59 Drugs)")
    ax.set_title("B. Zero-Shot Analog Generalization (Unseen FDA Drugs)")

    out_path = RESULTS_DIR / "fig5_cellgemma_audit_and_twins.png"
    fig.savefig(out_path, dpi=220)
    plt.close(fig)
    return out_path


def main() -> None:
    p4 = make_fig4_tcga()
    p5 = make_fig5_cellgemma()
    print("Generated & copied:", p4)
    print("Generated & copied:", p5)


if __name__ == "__main__":
    main()
