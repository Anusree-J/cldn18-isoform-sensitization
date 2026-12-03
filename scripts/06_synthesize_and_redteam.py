"""Step 5B: Cross-Line Replication, MOA Enrichment, AlphaGenome TF Bridge & Lung-Safety Red-Teaming."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"

AG_TFS = ["FOXA1", "FOXA2", "GATA4", "GATA6", "HNF1A", "HNF1B", "HNF4A", "FOS", "JUN", "KLF5"]
TUMOR_LINES = ["KATO III", "Hs 766T", "Panc 03.27", "PANC-1", "SNU-1"]


def main() -> None:
    df = pd.read_parquet(RESULTS_DIR / "tahoe_wetlab_exhaustive_4lines.parquet")
    drug_meta = pd.read_parquet(DATA_DIR / "tahoe_drugs.parquet")[
        ["drug", "targets", "moa-broad", "moa-fine", "human-approved", "clinical-trials"]
    ].drop_duplicates(subset=["drug"])

    cldn = df[df["gene_name"] == "CLDN18"].merge(drug_meta, on="drug", how="left")
    print(f"Total wet-lab CLDN18 tests across target lines: {len(cldn):,}")

    # 1. All statistically significant CLDN18 upregulators across tumor lines (padj < 0.05, LFC > 0.75, n_cells >= 200)
    tumor = cldn[cldn["Cell_Name_Vevo"].isin(TUMOR_LINES)].copy()
    lung = cldn[cldn["Cell_Name_Vevo"] == "A549"].copy()

    sig_t = tumor[
        (tumor["padj"] < 0.05) & (tumor["log2FoldChange"] > 0.75) & (tumor["n_cells_trt"] >= 200)
    ].copy()
    print(f"\nSignificant tumor CLDN18 upregulators (padj<0.05, LFC>0.75, n_cells>=200): {len(sig_t)} events across {sig_t['drug'].nunique()} unique drugs")

    # 2. Cross-line & multi-dose replication table (attach A549 lung max LFC & min padj as safety control!)
    lung_agg = lung.groupby("drug", as_index=False).agg(
        lung_max_lfc=("log2FoldChange", "max"),
        lung_min_padj=("padj", "min"),
        lung_sig_up=("padj", lambda s: int(((s < 0.05) & (lung.loc[s.index, "log2FoldChange"] > 0.75)).sum())),
    )

    # Also compute per-drug mean LFC across ALL tumor lines (at best dose per line)
    best_per_line = (
        tumor[tumor["n_cells_trt"] >= 200]
        .sort_values("log2FoldChange", ascending=False)
        .groupby(["drug", "Cell_Name_Vevo"], as_index=False)
        .first()
    )
    piv_lfc = best_per_line.pivot(index="drug", columns="Cell_Name_Vevo", values="log2FoldChange")
    piv_padj = best_per_line.pivot(index="drug", columns="Cell_Name_Vevo", values="padj")

    rep_tbl = (
        sig_t.groupby("drug", as_index=False)
        .agg(
            n_sig_events=("padj", "count"),
            n_sig_lines=("Cell_Name_Vevo", "nunique"),
            sig_lines=("Cell_Name_Vevo", lambda s: ",".join(sorted(set(s)))),
            doses=("concentration", lambda s: ",".join(sorted({str(x) for x in s}))),
            max_lfc=("log2FoldChange", "max"),
            min_padj=("padj", "min"),
            max_baseMean=("baseMean", "max"),
            min_cells=("n_cells_trt", "min"),
            moa=("moa-fine", "first"),
            targets=("targets", "first"),
            approved=("human-approved", "first"),
        )
        .merge(lung_agg, on="drug", how="left")
    )

    for ln in ["KATO III", "Hs 766T", "Panc 03.27", "PANC-1"]:
        if ln in piv_lfc.columns:
            rep_tbl[f"lfc_{ln.replace(' ', '_')}"] = rep_tbl["drug"].map(piv_lfc[ln])

    # Sort by multi-line/multi-event replication, then statistical significance!
    rep_tbl["lung_safe"] = (rep_tbl["lung_sig_up"].fillna(0) == 0) & (rep_tbl["lung_max_lfc"].fillna(0) < 1.0)
    rep_tbl["neg_log10_padj"] = -np.log10(rep_tbl["min_padj"].clip(lower=1e-300))
    rep_tbl["discovery_rank_score"] = (
        rep_tbl["n_sig_lines"] * 2.5
        + rep_tbl["n_sig_events"] * 1.0
        + rep_tbl["max_lfc"] * 0.8
        + np.minimum(rep_tbl["neg_log10_padj"], 15.0) * 0.4
        + rep_tbl["lung_safe"].astype(float) * 2.0
    )
    rep_tbl = rep_tbl.sort_values("discovery_rank_score", ascending=False).reset_index(drop=True)
    rep_tbl.to_csv(RESULTS_DIR / "tahoe_wetlab_ranked_cldn18_inducers.csv", index=False)

    show_cols = [
        "drug", "approved", "moa", "n_sig_lines", "n_sig_events", "sig_lines",
        "max_lfc", "min_padj", "max_baseMean", "lung_max_lfc", "lung_safe",
    ]
    print("\n=== TOP 30 CROSS-LINE & SIGNIFICANCE-RANKED WET-LAB CLDN18 INDUCERS (n_cells >= 200) ===")
    print(rep_tbl[show_cols].head(30).to_string(index=False))

    print("\n=== MULTI-LINE OR MULTI-DOSE REPLICATED HITS (n_sig_events >= 2) ===")
    multi = rep_tbl[rep_tbl["n_sig_events"] >= 2]
    print(multi[show_cols + ["doses", "targets"]].to_string(index=False))

    # 3. MOA-Class Enrichment across ALL tumor lines (Fisher's exact test + Mann-Whitney U on CLDN18 log2FC)
    print("\n=== DRUG CLASS (MOA) ENRICHMENT FOR WET-LAB CLDN18 INDUCTION ===")
    t_valid = tumor[(tumor["n_cells_trt"] >= 200) & tumor["log2FoldChange"].notna() & (tumor["moa-fine"].notna()) & (tumor["moa-fine"] != "unclear")].copy()
    t_valid["is_sig_up"] = (t_valid["padj"] < 0.05) & (t_valid["log2FoldChange"] > 0.75)
    moa_rows = []
    tot_pos = int(t_valid["is_sig_up"].sum())
    tot_neg = int((~t_valid["is_sig_up"]).sum())
    for moa, grp in t_valid.groupby("moa-fine"):
        if len(grp) < 15:
            continue
        k_pos = int(grp["is_sig_up"].sum())
        k_neg = int((~grp["is_sig_up"]).sum())
        _, p_fish = stats.fisher_exact([[k_pos, k_neg], [tot_pos - k_pos, tot_neg - k_neg]], alternative="greater")
        other = t_valid[t_valid["moa-fine"] != moa]["log2FoldChange"]
        _, p_mwu = stats.mannwhitneyu(grp["log2FoldChange"], other, alternative="greater")
        moa_rows.append({
            "moa": moa,
            "n_tests": len(grp),
            "n_sig_up": k_pos,
            "hit_rate_pct": round(100.0 * k_pos / len(grp), 2),
            "mean_lfc": round(float(grp["log2FoldChange"].mean()), 3),
            "fisher_p": p_fish,
            "mwu_p": p_mwu,
            "example_hits": ",".join(sorted(set(grp[grp["is_sig_up"]]["drug"]))[:4]),
        })
    moa_df = pd.DataFrame(moa_rows).sort_values("fisher_p").reset_index(drop=True)
    moa_df.to_csv(RESULTS_DIR / "tahoe_moa_enrichment.csv", index=False)
    print(moa_df.head(15).to_string(index=False))

    # 4. Global AlphaGenome TF Correlation across ALL ~4,000+ tumor wet-lab perturbations!
    print("\n=== GLOBAL CORRELATION: CLDN18 log2FC vs ALPHAGENOME TFs ACROSS ALL WET-LAB TUMOR TESTS ===")
    t_all = df[df["Cell_Name_Vevo"].isin(TUMOR_LINES) & (df["n_cells_trt"] >= 200)]
    piv = t_all.pivot_table(index=["Cell_Name_Vevo", "drug", "concentration", "plate"], columns="gene_name", values="log2FoldChange")
    corr_rows = []
    for tf in AG_TFS:
        if tf not in piv.columns:
            continue
        sub = piv[["CLDN18", tf]].dropna()
        r_p, p_p = stats.pearsonr(sub["CLDN18"], sub[tf])
        r_s, p_s = stats.spearmanr(sub["CLDN18"], sub[tf])
        # Also compare TF log2FC in CLDN18-up hits vs non-hits
        corr_rows.append({
            "TF": tf,
            "n_pairs": len(sub),
            "pearson_r": round(r_p, 4),
            "pearson_p": p_p,
            "spearman_rho": round(r_s, 4),
            "spearman_p": p_s,
        })
    corr_df = pd.DataFrame(corr_rows).sort_values("spearman_rho", ascending=False)
    corr_df.to_csv(RESULTS_DIR / "alphagenome_tf_wetlab_correlation.csv", index=False)
    print(corr_df.to_string(index=False))

    # Also check specifically in KATO III (highest signal-to-noise CLDN18.2 line!)
    print("\n=== KATO III (HIGH-SNR GASTRIC) CORRELATION: CLDN18 log2FC vs ALPHAGENOME TFs ===")
    k_all = df[(df["Cell_Name_Vevo"] == "KATO III") & (df["n_cells_trt"] >= 200)]
    kpiv = k_all.pivot_table(index=["drug", "concentration", "plate"], columns="gene_name", values="log2FoldChange")
    k_rows = []
    for tf in AG_TFS:
        if tf not in kpiv.columns:
            continue
        sub = kpiv[["CLDN18", tf]].dropna()
        r_s, p_s = stats.spearmanr(sub["CLDN18"], sub[tf])
        r_p, p_p = stats.pearsonr(sub["CLDN18"], sub[tf])
        k_rows.append({"TF": tf, "n": len(sub), "spearman_rho": round(r_s, 4), "spearman_p": p_s, "pearson_r": round(r_p, 4)})
    k_df = pd.DataFrame(k_rows).sort_values("spearman_rho", ascending=False)
    print(k_df.to_string(index=False))


if __name__ == "__main__":
    main()
