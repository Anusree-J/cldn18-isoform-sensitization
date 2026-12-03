"""Step 13: Isoform-Level CLDN18.2 (ENST00000343735.8) vs CLDN18.1 (ENST00000183605.9)
Validation via UCSC Xena TOIL across TCGA-PAAD, TCGA-STAD, and TCGA-LUAD,
plus Exhaustive Tahoe-100M Cross-Plate Replicate & Cytotoxicity Audit.

Outputs:
  - results/tcga_xena_isoform_specificity.csv
  - results/tcga_xena_isoform_correlations.csv
  - results/tahoe_cross_plate_replicate_audit.csv
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"


def xena_post(expr: str):
    out = subprocess.check_output(
        [
            "curl", "-sS", "--max-time", "45", "-X", "POST",
            "https://toil.xenahubs.net/data/",
            "-H", "Content-Type: text/plain",
            "--data-binary", expr,
        ],
        timeout=60,
    )
    return json.loads(out.decode())


def partial_spearman(x: pd.Series, y: pd.Series, z: pd.Series) -> tuple[float, float, int]:
    sub = pd.DataFrame({"x": x, "y": y, "z": z}).dropna()
    if len(sub) < 12:
        return np.nan, np.nan, len(sub)
    rx, ry, rz = sub["x"].rank(), sub["y"].rank(), sub["z"].rank()
    res_x = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    res_y = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    rho, p = spearmanr(res_x, res_y)
    return float(rho), float(p), len(sub)


def run_xena_isoform_validation() -> None:
    df = pd.read_parquet(DATA_DIR / "tcga_paad_stad_luad_patients.parquet")
    sample_ids = list(df["sampleId"].unique())
    print(f"1. Querying UCSC Xena TOIL isoform TPM for {len(sample_ids)} TCGA tumors...")

    # Xena fetch expression for exact sample list & 2 transcripts
    s_edn = " ".join(f'"{s}"' for s in sample_ids)
    expr = (
        f'(fetch [{{:table "TcgaTargetGtex_rsem_isoform_tpm" '
        f':columns ["ENST00000343735.8" "ENST00000183605.9"] '
        f':samples [{s_edn}]}}])'
    )
    vals = xena_post(expr)
    # Xena fetch returns a list of column lists (or wrapped by table); unwrap cleanly
    if len(vals) == 1 and isinstance(vals[0], list) and len(vals[0]) == 2 and isinstance(vals[0][0], list):
        vals = vals[0]
    # Note: TOIL isoform_tpm values are stored as log2(TPM + 0.001)
    cldn18_2_log2 = np.array([np.nan if v is None else float(v) for v in vals[0]], dtype=float)
    cldn18_1_log2 = np.array([np.nan if v is None else float(v) for v in vals[1]], dtype=float)
    iso_df = pd.DataFrame(
        {
            "sampleId": sample_ids,
            "CLDN18_2_log2_tpm": cldn18_2_log2,
            "CLDN18_1_log2_tpm": cldn18_1_log2,
            "CLDN18_2_tpm": np.maximum(0.0, (2.0 ** cldn18_2_log2) - 0.001),
            "CLDN18_1_tpm": np.maximum(0.0, (2.0 ** cldn18_1_log2) - 0.001),
        }
    )
    iso_df["CLDN18_2_frac"] = iso_df["CLDN18_2_tpm"] / (iso_df["CLDN18_2_tpm"] + iso_df["CLDN18_1_tpm"] + 1e-9)

    df = df.drop(columns=[c for c in iso_df.columns if c != "sampleId" and c in df.columns]).merge(iso_df, on="sampleId", how="left")
    df.to_parquet(DATA_DIR / "tcga_paad_stad_luad_patients.parquet", index=False)

    # Summarize isoform dominance per cancer type
    spec_rows = []
    for cancer in ["PAAD", "STAD", "LUAD"]:
        sub = df[df["cancer"] == cancer].dropna(subset=["CLDN18_2_tpm", "CLDN18_1_tpm"])
        expressed = sub[(sub["CLDN18_2_tpm"] + sub["CLDN18_1_tpm"]) >= 1.0]
        spec_rows.append(
            {
                "cancer": cancer,
                "n_matched": len(sub),
                "n_expressed_ge1tpm": len(expressed),
                "med_CLDN18_2_tpm": round(float(sub["CLDN18_2_tpm"].median()), 3),
                "med_CLDN18_1_tpm": round(float(sub["CLDN18_1_tpm"].median()), 3),
                "mean_CLDN18_2_tpm": round(float(sub["CLDN18_2_tpm"].mean()), 2),
                "mean_CLDN18_1_tpm": round(float(sub["CLDN18_1_tpm"].mean()), 2),
                "med_CLDN18_2_frac_expressed": round(float(expressed["CLDN18_2_frac"].median() * 100), 2),
                "pct_CLDN18_2_dominant_gt90": round(float((expressed["CLDN18_2_frac"] > 0.90).mean() * 100), 1),
                "pct_CLDN18_1_dominant_gt90": round(float((expressed["CLDN18_2_frac"] < 0.10).mean() * 100), 1),
            }
        )
    spec_df = pd.DataFrame(spec_rows)
    spec_df.to_csv(RESULTS_DIR / "tcga_xena_isoform_specificity.csv", index=False)
    print("\n=== TRUE ISOFORM-LEVEL CLDN18.2 vs CLDN18.1 IN HUMAN TCGA TUMORS (UCSC XENA TOIL) ===")
    print(spec_df.to_string(index=False))

    # Re-test our GI-4 TFs, NKX2-1, ROCK2, EPAS1, MTOR, DNA Meth directly against ISOFORM-SPECIFIC CLDN18.2 & CLDN18.1!
    corr_rows = []
    for cancer in ["PAAD", "STAD", "LUAD"]:
        sub = df[df["cancer"] == cancer].copy()
        epi_cols = ["EPCAM_log2", "KRT8_log2", "KRT18_log2", "KRT19_log2"]
        sub["epi_purity"] = pd.concat([(sub[c] - sub[c].mean()) / sub[c].std(ddof=0) for c in epi_cols], axis=1).mean(axis=1)
        for iso_col, iso_lbl in [("CLDN18_2_log2_tpm", "CLDN18.2_Exon1b"), ("CLDN18_1_log2_tpm", "CLDN18.1_Exon1a")]:
            for feat in ["gi4_tf_score", "NKX2-1_log2", "ROCK2_log2", "EPAS1_log2", "MTOR_log2", "CLDN18_meth_beta"]:
                pair = sub[[iso_col, feat]].dropna()
                if len(pair) < 20:
                    continue
                rho, p = spearmanr(pair[iso_col], pair[feat])
                pr, pp, _ = partial_spearman(sub[iso_col], sub[feat], sub["epi_purity"])
                corr_rows.append(
                    {
                        "cancer": cancer,
                        "isoform": iso_lbl,
                        "feature": feat,
                        "n": len(pair),
                        "raw_rho": round(float(rho), 4),
                        "raw_p": float(p),
                        "purity_adj_rho": round(float(pr), 4),
                        "purity_adj_p": float(pp),
                    }
                )
    corr_df = pd.DataFrame(corr_rows)
    corr_df.to_csv(RESULTS_DIR / "tcga_xena_isoform_correlations.csv", index=False)
    print("\n=== ISOFORM-SPECIFIC CORRELATIONS (CLDN18.2 Exon 1b vs CLDN18.1 Exon 1a) ===")
    print(corr_df[corr_df["feature"].isin(["gi4_tf_score", "NKX2-1_log2", "ROCK2_log2", "EPAS1_log2", "CLDN18_meth_beta"])].to_string(index=False))


def run_tahoe_replicate_audit() -> None:
    df = pd.read_parquet(RESULTS_DIR / "tahoe_wetlab_exhaustive_4lines.parquet")
    cldn = df[df["gene_name"] == "CLDN18"].copy()
    leads = [
        "Bortezomib", "Ixazomib", "Hydroxyfasudil", "Belumosudil", "Belumosudil (mesylate)",
        "Ipatasertib", "Capivasertib", "Alpelisib", "Temsirolimus", "Sapanisertib",
        "Belzutifan", "4EGI-1", "Harringtonine", "vincristine", "Irinotecan", "Irinotecan (hydrochloride)",
    ]
    sub = cldn[cldn["drug"].isin(leads) & (cldn["n_cells_trt"] >= 200)].copy()
    rows = []
    for drug in leads:
        dsub = sub[sub["drug"] == drug]
        if len(dsub) == 0:
            continue
        gi = dsub[dsub["Cell_Name_Vevo"].isin(["KATO III", "SNU-1", "PANC-1", "Hs 766T", "Panc 03.27"])]
        kato = dsub[dsub["Cell_Name_Vevo"] == "KATO III"]
        a549 = dsub[dsub["Cell_Name_Vevo"] == "A549"]
        gi_sig_up = gi[(gi["padj"] < 0.05) & (gi["log2FoldChange"] > 0.4)]
        gi_sig_dn = gi[(gi["padj"] < 0.05) & (gi["log2FoldChange"] < -0.4)]
        rows.append(
            {
                "drug": drug,
                "n_gi_tests_ge200": len(gi),
                "n_gi_sig_up": len(gi_sig_up),
                "n_gi_sig_down": len(gi_sig_dn),
                "n_kato_plates_tested": kato["plate"].nunique(),
                "n_kato_sig_up": int(((kato["padj"] < 0.05) & (kato["log2FoldChange"] > 0.4)).sum()),
                "kato_med_lfc": round(float(kato["log2FoldChange"].median()), 3) if len(kato) else np.nan,
                "kato_max_lfc": round(float(kato["log2FoldChange"].max()), 3) if len(kato) else np.nan,
                "kato_min_padj": float(kato["padj"].min()) if kato["padj"].notna().any() else np.nan,
                "med_rel_viability_kato": round(float((kato["n_cells_trt"] / kato["n_cells_ctrl"]).median()), 3) if len(kato) else np.nan,
                "a549_med_lfc": round(float(a549["log2FoldChange"].median()), 3) if len(a549) else np.nan,
                "a549_sig_up": int(((a549["padj"] < 0.05) & (a549["log2FoldChange"] > 0.4)).sum()),
                "sig_up_conditions": "; ".join(
                    f"{r.Cell_Name_Vevo} p{r.plate} {r.concentration}uM ({r.log2FoldChange:+.2f})"
                    for r in gi_sig_up.sort_values("padj").itertuples()
                ),
            }
        )
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS_DIR / "tahoe_cross_plate_replicate_audit.csv", index=False)
    print("\n=== TAHOE-100M CROSS-PLATE REPLICATE & VIABILITY AUDIT (ALL LEAD COMPOUNDS) ===")
    print(out[["drug", "n_gi_tests_ge200", "n_gi_sig_up", "n_gi_sig_down", "n_kato_plates_tested", "n_kato_sig_up", "kato_med_lfc", "a549_med_lfc", "a549_sig_up"]].to_string(index=False))


def main() -> None:
    run_xena_isoform_validation()
    run_tahoe_replicate_audit()


if __name__ == "__main__":
    main()
