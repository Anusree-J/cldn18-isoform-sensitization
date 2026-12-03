"""Step 8c: Quantitative Calibration & Zero-Shot Twin-Matching Audit of Poised CellGemma Screen.

Produces:
  - results/cellgemma_poised_calibration_metrics.csv
  - results/cellgemma_unseen_analog_twins.csv
"""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

PROJECT_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_DIR / "results"


def jaccard(a: set[str], b: set[str]) -> float:
    u = len(a | b)
    return len(a & b) / u if u else 0.0


def main() -> None:
    raw = pd.read_csv(RESULTS_DIR / "cellgemma_poised_raw_reps.csv")
    summary = pd.read_csv(RESULTS_DIR / "cellgemma_poised_summary.csv")
    baselines = pd.read_csv(RESULTS_DIR / "poised_dmso_baselines_summary.csv")

    pos = summary[summary["tier"] == "wetlab_positive_benchmark"]
    neg = summary[summary["tier"] == "wetlab_negative_control"]

    cal_rows = []
    for col in [
        "KATO III",
        "Hs 766T",
        "Panc 03.27",
        "CFPAC-1",
        "A549",
        "tumor_cldn18_lfc",
        "tumor_cldn18_up_rate",
        "tumor_core_tf_lfc",
        "tumor_ag_tf_lfc",
        "tumor_ag_tf_hits",
        "poised_selectivity_score",
    ]:
        if col not in summary.columns:
            continue
        u, p = mannwhitneyu(pos[col], neg[col], alternative="greater")
        auc = float(u / (len(pos) * len(neg)))
        cal_rows.append(
            {
                "metric": col,
                "pos_n": len(pos),
                "neg_n": len(neg),
                "pos_mean": float(pos[col].mean()),
                "neg_mean": float(neg[col].mean()),
                "roc_auc": round(auc, 4),
                "mwu_p": float(p),
            }
        )

    # Zero-shot transcriptomic twin matching across GI tumor lines
    tumor = raw[raw["organ"].isin(["Gastric", "Pancreas"])]
    drug_sets: dict[str, set[str]] = {}
    drug_tier: dict[str, str] = {}
    for d, gdf in tumor.groupby("drug_name"):
        s: set[str] = set()
        for row in gdf["top15_up"].dropna():
            s.update(x for x in str(row).split(",") if x)
        drug_sets[str(d)] = s
        drug_tier[str(d)] = str(gdf["tier"].iloc[0])

    pos_list = [d for d, t in drug_tier.items() if t == "wetlab_positive_benchmark"]
    neg_list = [d for d, t in drug_tier.items() if t == "wetlab_negative_control"]

    loo_pos_sim, loo_neg_sim = [], []
    for d in pos_list:
        loo_pos_sim.append(np.mean([jaccard(drug_sets[d], drug_sets[p]) for p in pos_list if p != d]))
    for d in neg_list:
        loo_neg_sim.append(np.mean([jaccard(drug_sets[d], drug_sets[p]) for p in pos_list]))
    u_loo, p_loo = mannwhitneyu(loo_pos_sim, loo_neg_sim, alternative="greater")
    cal_rows.append(
        {
            "metric": "loo_top15_jaccard_to_positives",
            "pos_n": len(pos_list),
            "neg_n": len(neg_list),
            "pos_mean": float(np.mean(loo_pos_sim)),
            "neg_mean": float(np.mean(loo_neg_sim)),
            "roc_auc": round(float(u_loo / (len(pos_list) * len(neg_list))), 4),
            "mwu_p": float(p_loo),
        }
    )

    cal_df = pd.DataFrame(cal_rows)
    cal_df.to_csv(RESULTS_DIR / "cellgemma_poised_calibration_metrics.csv", index=False)

    # Mechanism-matched twin pairs
    pairs = [
        ("Omacetaxine Mepesuccinate", "Harringtonine", "Translation inhibitor (FDA analog)", False),
        ("Inavolisib", "Alpelisib", "PI3Ka inhibitor (FDA analog)", False),
        ("Netarsudil", "Hydroxyfasudil", "ROCK1/2 inhibitor (FDA analog)", False),
        ("Fasudil", "Hydroxyfasudil", "ROCK1/2 inhibitor (parent drug)", False),
        ("Belumosudil", "Hydroxyfasudil", "ROCK2 inhibitor (FDA, also in Tahoe)", True),
        ("Carfilzomib", "Ixazomib", "Proteasome inhibitor (FDA analog)", False),
        ("Carfilzomib", "Bortezomib", "Proteasome inhibitor (FDA analog)", False),
        ("Capivasertib", "Ipatasertib", "AKT1/2/3 inhibitor (FDA, also in Tahoe)", True),
    ]
    twin_rows = []
    for unseen, twin, desc, in_tahoe in pairs:
        s_u = drug_sets[unseen]
        j_twin = jaccard(s_u, drug_sets[twin])
        others = [jaccard(s_u, drug_sets[o]) for o in drug_sets if o not in (unseen, twin)]
        rank = 1 + sum(x > j_twin for x in others)
        pct = float(np.mean([j_twin > x for x in others]) * 100.0)
        shared_genes = sorted(s_u & drug_sets[twin])
        sm_row = summary[summary["drug_name"] == unseen].iloc[0]
        twin_rows.append(
            {
                "analog_drug": unseen,
                "wetlab_twin": twin,
                "mechanism": desc,
                "in_tahoe": in_tahoe,
                "jaccard_top15_up": round(j_twin, 4),
                "n_shared_top15_genes": len(shared_genes),
                "rank_among_59_drugs": int(rank),
                "percentile": round(pct, 1),
                "tumor_core_tf_lfc": round(float(sm_row["tumor_core_tf_lfc"]), 5),
                "shared_sample_genes": ",".join(shared_genes[:12]),
            }
        )
    twin_df = pd.DataFrame(twin_rows).sort_values("rank_among_59_drugs")
    twin_df.to_csv(RESULTS_DIR / "cellgemma_unseen_analog_twins.csv", index=False)

    print("Saved calibration ->", RESULTS_DIR / "cellgemma_poised_calibration_metrics.csv")
    print("Saved twin matches ->", RESULTS_DIR / "cellgemma_unseen_analog_twins.csv")
    print("\n=== BASELINE CLDN18 RANKS (EXPLAINING CELLGEMMA TOP-1000 VISIBILITY GAP) ===")
    print(baselines[["cell_line", "organ", "n_cells", "CLDN18", "cldn18_rank", "in_source_top1000"]].to_string(index=False))
    print("\n=== ZERO-SHOT TWIN MATCHES ===")
    print(twin_df[["analog_drug", "wetlab_twin", "in_tahoe", "jaccard_top15_up", "rank_among_59_drugs", "percentile", "tumor_core_tf_lfc"]].to_string(index=False))


if __name__ == "__main__":
    main()
