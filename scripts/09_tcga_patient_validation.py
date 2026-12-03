"""Step 9: Human tumor validation in TCGA-PAAD, TCGA-STAD, and TCGA-LUAD.

Queries the public cBioPortal REST API (TCGA PanCancer Atlas 2018 + Firehose Legacy HM450 methylation)
for real human pancreatic (PAAD), gastric (STAD), and lung (LUAD) patient tumors to validate:
  1. Tissue-specific cis-regulatory TF grammar: GI CLDN18.2 TFs (FOXA2, HNF1B, GATA6, KLF5, GATA4, HNF4A,
     FOXA1, HNF1A, JUN, FOS) in PAAD/STAD vs lung CLDN18.1 TF (NKX2-1) in LUAD.
  2. Real-world patient stratification: Exact % of currently CLDN18-ineligible (CLDN18-low) PAAD and STAD
     patients who fall into the 'GI-TF Poised' sensitizable subgroup vs 'Non-Poised / Basal-like',
     tested across multiple clinical cutoffs + verified against HM450 CLDN18 promoter DNA methylation.
  3. Drug-pathway & RPPA proteomic signatures (PI3K/AKT/mTOR, ROCK/RHOA, HIF-2a/EPAS1, proteasome,
     translation) and clinical/molecular subtype associations (TCGA-STAD CIN/GS/MSI/EBV; PAAD Classical vs Basal).

Outputs:
  - data/tcga_paad_stad_luad_patients.parquet
  - results/tcga_tf_cldn18_correlations.csv
  - results/tcga_patient_subgroups_summary.csv
  - results/tcga_rppa_cldn18_correlations.csv
  - results/tcga_subtypes_and_mutations.csv
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"

STUDIES = {
    "PAAD": ("paad_tcga_pan_can_atlas_2018", "paad_tcga"),
    "STAD": ("stad_tcga_pan_can_atlas_2018", "stad_tcga"),
    "LUAD": ("luad_tcga_pan_can_atlas_2018", "luad_tcga"),
}

GENES = [
    # Target & lineage controls
    "CLDN18", "NKX2-1",
    # AlphaGenome CLDN18.2 TF grammar (10 TFs)
    "FOXA1", "FOXA2", "GATA4", "GATA6", "HNF1A", "HNF1B", "HNF4A", "FOS", "JUN", "KLF5",
    # PDAC Classical vs Basal-like markers
    "TFF1", "KRT17", "S100A2", "TP63", "KRT5",
    # Drug-target pathway genes (PI3K/AKT/mTOR, ROCK/RHOA, HIF-2a, Translation, Proteasome)
    "PIK3CA", "AKT1", "AKT2", "MTOR", "RPS6KB1", "EIF4E", "EIF4EBP1",
    "ROCK1", "ROCK2", "RHOA", "EPAS1", "HIF1A", "PSMB5", "PSMB6",
    # Clinical drivers / IHC comparators
    "KRAS", "TP53", "SMAD4", "CDH1", "ARID1A", "ERBB2",
]

CORE_POISED_TFS = ["FOXA2", "HNF1B", "GATA6", "KLF5"]
ALL_AG_TFS = ["FOXA1", "FOXA2", "GATA4", "GATA6", "HNF1A", "HNF1B", "HNF4A", "FOS", "JUN", "KLF5"]
BASAL_MARKERS = ["KRT17", "S100A2", "TP63", "KRT5"]
RPPA_GENES = ["AKT1", "AKT2", "MTOR", "RPS6KB1", "EIF4E", "EIF4EBP1", "PIK3CA", "ERBB2", "CDH1", "TP53", "SMAD4", "GATA6", "FOXA1", "JUN"]
MUT_GENES = ["KRAS", "TP53", "SMAD4", "PIK3CA", "ARID1A", "CDH1", "RHOA", "ERBB2"]


def curl_json(url: str, payload: dict | list | None = None):
    cmd = ["curl", "-sS", "--max-time", "45"]
    if payload is not None:
        cmd += ["-X", "POST", "-H", "Content-Type: application/json", "-d", json.dumps(payload)]
    cmd.append(url)
    out = subprocess.check_output(cmd, timeout=60)
    return json.loads(out)


def zscore(s: pd.Series) -> pd.Series:
    std = s.std(ddof=0)
    if pd.isna(std) or std == 0:
        return pd.Series(0.0, index=s.index)
    return (s - s.mean()) / std


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.minimum(1.0, np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1])
    out = np.empty_like(adj)
    out[order] = adj
    return out


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    print("1. Resolving Entrez IDs from cBioPortal...")
    g_resp = curl_json("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", GENES)
    sym_to_entrez = {g["hugoGeneSymbol"]: int(g["entrezGeneId"]) for g in g_resp}
    entrez_to_sym = {v: k for k, v in sym_to_entrez.items()}
    print(f"   Resolved {len(sym_to_entrez)}/{len(GENES)} genes.")

    all_patient_dfs = []
    corr_rows = []
    rppa_rows = []
    subgroup_rows = []
    subtype_mut_rows = []

    for cancer, (pan_study, legacy_study) in STUDIES.items():
        print(f"\n2. Fetching TCGA-{cancer} ({pan_study})...")
        # mRNA RSEM continuous
        mrna_data = curl_json(
            f"https://www.cbioportal.org/api/molecular-profiles/{pan_study}_rna_seq_v2_mrna/molecular-data/fetch",
            {"sampleListId": f"{pan_study}_rna_seq_v2_mrna", "entrezGeneIds": list(sym_to_entrez.values())},
        )
        mrna_df = pd.DataFrame(
            [
                {"sampleId": r["sampleId"], "patientId": r["patientId"], "gene": entrez_to_sym[int(r["entrezGeneId"])], "rsem": float(r["value"])}
                for r in mrna_data
                if r.get("value") is not None and int(r["entrezGeneId"]) in entrez_to_sym
            ]
        )
        piv = mrna_df.pivot_table(index=["sampleId", "patientId"], columns="gene", values="rsem", aggfunc="mean").reset_index()
        piv["cancer"] = cancer
        # Add log2(RSEM + 1) columns
        for g in sym_to_entrez:
            if g in piv.columns:
                piv[f"{g}_log2"] = np.log2(np.maximum(0.0, piv[g].astype(float)) + 1.0)

        # Clinical data (patient-level: SUBTYPE, STAGE, OS_MONTHS, OS_STATUS)
        clin_pat = curl_json(f"https://www.cbioportal.org/api/studies/{pan_study}/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY")
        clin_map: dict[str, dict[str, str]] = {}
        keep_attrs = {"SUBTYPE", "AJCC_PATHOLOGIC_TUMOR_STAGE", "OS_MONTHS", "OS_STATUS", "SEX", "AGE"}
        for rec in clin_pat:
            if rec["clinicalAttributeId"] in keep_attrs:
                clin_map.setdefault(rec["patientId"], {})[rec["clinicalAttributeId"]] = rec["value"]
        clin_df = pd.DataFrame([{"patientId": pid, **vals} for pid, vals in clin_map.items()])
        piv = piv.merge(clin_df, on="patientId", how="left")

        # CLDN18 HM450 DNA methylation from Firehose Legacy (exact same TCGA sample IDs!)
        try:
            meth_data = curl_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{legacy_study}_methylation_hm450/molecular-data/fetch",
                {"sampleListId": f"{legacy_study}_methylation_hm450", "entrezGeneIds": [sym_to_entrez["CLDN18"]]},
            )
            meth_df = pd.DataFrame(
                [{"sampleId": r["sampleId"], "CLDN18_meth_beta": float(r["value"])} for r in meth_data if r.get("value") is not None]
            ).drop_duplicates("sampleId")
            piv = piv.merge(meth_df, on="sampleId", how="left")
        except Exception as e:
            print(f"   Methylation warning for {cancer}: {e}")
            piv["CLDN18_meth_beta"] = np.nan

        # RPPA protein data
        rppa_entrez = [sym_to_entrez[g] for g in RPPA_GENES if g in sym_to_entrez]
        try:
            rppa_data = curl_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{pan_study}_rppa/molecular-data/fetch",
                {"sampleListId": f"{pan_study}_rppa", "entrezGeneIds": rppa_entrez},
            )
            rppa_df = pd.DataFrame(
                [
                    {"sampleId": r["sampleId"], "gene": entrez_to_sym[int(r["entrezGeneId"])], "rppa": float(r["value"])}
                    for r in rppa_data
                    if r.get("value") is not None and int(r["entrezGeneId"]) in entrez_to_sym
                ]
            )
            if len(rppa_df):
                rppa_piv = rppa_df.pivot_table(index="sampleId", columns="gene", values="rppa", aggfunc="mean")
                rppa_piv.columns = [f"RPPA_{c}" for c in rppa_piv.columns]
                piv = piv.merge(rppa_piv.reset_index(), on="sampleId", how="left")
        except Exception as e:
            print(f"   RPPA warning for {cancer}: {e}")

        # Somatic mutations in key driver genes
        mut_entrez = [sym_to_entrez[g] for g in MUT_GENES if g in sym_to_entrez]
        try:
            mut_data = curl_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{pan_study}_mutations/mutations/fetch",
                {"sampleListId": f"{pan_study}_sequenced", "entrezGeneIds": mut_entrez},
            )
            mut_pairs = {(m["sampleId"], entrez_to_sym[int(m["entrezGeneId"])]) for m in mut_data if int(m["entrezGeneId"]) in entrez_to_sym}
            for mg in MUT_GENES:
                piv[f"MUT_{mg}"] = [int((sid, mg) in mut_pairs) for sid in piv["sampleId"]]
        except Exception as e:
            print(f"   Mutation warning for {cancer}: {e}")

        # Composite scores (within-cohort standardized z-scores on log2 RSEM, skipna=True)
        piv["poised_tf_score"] = pd.concat([zscore(piv[f"{g}_log2"]) for g in CORE_POISED_TFS], axis=1).mean(axis=1)
        piv["gi4_tf_score"] = pd.concat([zscore(piv[f"{g}_log2"]) for g in ["GATA4", "GATA6", "HNF1B", "FOXA2"]], axis=1).mean(axis=1)
        piv["full_ag_tf_score"] = pd.concat([zscore(piv[f"{g}_log2"]) for g in ALL_AG_TFS], axis=1).mean(axis=1)
        piv["basal_score"] = pd.concat([zscore(piv[f"{g}_log2"]) for g in BASAL_MARKERS if f"{g}_log2" in piv.columns], axis=1).mean(axis=1)
        piv["pi3k_akt_mtor_score"] = pd.concat([zscore(piv[f"{g}_log2"]) for g in ["PIK3CA", "AKT1", "AKT2", "MTOR", "RPS6KB1", "EIF4E"]], axis=1).mean(axis=1)
        piv["rock_score"] = pd.concat([zscore(piv[f"{g}_log2"]) for g in ["ROCK1", "ROCK2", "RHOA"]], axis=1).mean(axis=1)

        # Patient stratification using clinical CLDN18-high cutoff (top 35% ~ clinical IHC 2+/3+ eligibility rate)
        q65 = float(piv["CLDN18_log2"].quantile(0.65))
        poised_med = float(piv["poised_tf_score"].median())
        def assign_group(row):
            if row["CLDN18_log2"] >= q65:
                return "CLDN18_High_Eligible"
            elif row["poised_tf_score"] >= poised_med:
                return "CLDN18_Low_Poised_Targetable"
            else:
                return "CLDN18_Low_NonPoised_Basal"
        piv["patient_group"] = piv.apply(assign_group, axis=1)

        all_patient_dfs.append(piv)
        print(f"   TCGA-{cancer}: n={len(piv)} tumors | CLDN18 median RSEM={piv['CLDN18'].median():.1f}, Q65={np.expm1(q65*np.log(2)):.1f}, meth n={piv['CLDN18_meth_beta'].notna().sum()}")

        # 3. Spearman correlations of CLDN18_log2 with TFs, pathways, basal markers, methylation
        test_features = [f"{g}_log2" for g in GENES if g != "CLDN18" and f"{g}_log2" in piv.columns] + [
            "poised_tf_score", "full_ag_tf_score", "basal_score", "pi3k_akt_mtor_score", "rock_score", "CLDN18_meth_beta"
        ]
        c_rows = []
        for feat in test_features:
            sub = piv[["CLDN18_log2", feat]].dropna()
            if len(sub) < 15:
                continue
            rho, pval = spearmanr(sub["CLDN18_log2"], sub[feat])
            c_rows.append({"cancer": cancer, "feature": feat.replace("_log2", ""), "n": len(sub), "spearman_rho": float(rho), "pvalue": float(pval)})
        fdr_vals = bh_fdr([r["pvalue"] for r in c_rows])
        for r, q in zip(c_rows, fdr_vals):
            r["fdr"] = float(q)
            corr_rows.append(r)

        # 4. RPPA correlations with CLDN18_log2
        rppa_cols = [c for c in piv.columns if c.startswith("RPPA_")]
        rc_rows = []
        for col in rppa_cols:
            sub = piv[["CLDN18_log2", col]].dropna()
            if len(sub) < 15:
                continue
            rho, pval = spearmanr(sub["CLDN18_log2"], sub[col])
            rc_rows.append({"cancer": cancer, "protein": col.replace("RPPA_", ""), "n": len(sub), "spearman_rho": float(rho), "pvalue": float(pval)})
        if rc_rows:
            rfdr = bh_fdr([r["pvalue"] for r in rc_rows])
            for r, q in zip(rc_rows, rfdr):
                r["fdr"] = float(q)
                rppa_rows.append(r)

        # 5. Subgroup summary across sensitivity thresholds (top 30%, 35%, 40% CLDN18 eligible)
        for elig_pct in [0.30, 0.35, 0.40]:
            cut = float(piv["CLDN18_log2"].quantile(1.0 - elig_pct))
            high = piv[piv["CLDN18_log2"] >= cut]
            low = piv[piv["CLDN18_log2"] < cut]
            low_poised = low[low["poised_tf_score"] >= poised_med]
            low_nonpoised = low[low["poised_tf_score"] < poised_med]
            # Compare methylation & basal score between low_poised vs low_nonpoised
            m_p = low_poised["CLDN18_meth_beta"].dropna()
            m_np = low_nonpoised["CLDN18_meth_beta"].dropna()
            meth_p = float(mannwhitneyu(m_p, m_np).pvalue) if len(m_p) >= 5 and len(m_np) >= 5 else np.nan
            basal_p = float(mannwhitneyu(low_poised["basal_score"], low_nonpoised["basal_score"]).pvalue)
            subgroup_rows.append(
                {
                    "cancer": cancer,
                    "n_total": len(piv),
                    "eligible_cutoff_pct": int(elig_pct * 100),
                    "cldn18_rsem_cutoff": round(float(2**cut - 1), 1),
                    "n_high_eligible": len(high),
                    "pct_high_eligible": round(100 * len(high) / len(piv), 1),
                    "n_low_poised": len(low_poised),
                    "pct_all_low_poised": round(100 * len(low_poised) / len(piv), 1),
                    "pct_ineligible_who_are_poised": round(100 * len(low_poised) / len(low), 1),
                    "n_low_nonpoised": len(low_nonpoised),
                    "pct_all_low_nonpoised": round(100 * len(low_nonpoised) / len(piv), 1),
                    "med_cldn18_high": round(float(high["CLDN18"].median()), 1),
                    "med_cldn18_low_poised": round(float(low_poised["CLDN18"].median()), 1),
                    "med_cldn18_low_nonpoised": round(float(low_nonpoised["CLDN18"].median()), 1),
                    "med_meth_high": round(float(high["CLDN18_meth_beta"].median()), 3) if high["CLDN18_meth_beta"].notna().any() else np.nan,
                    "med_meth_low_poised": round(float(m_p.median()), 3) if len(m_p) else np.nan,
                    "med_meth_low_nonpoised": round(float(m_np.median()), 3) if len(m_np) else np.nan,
                    "meth_poised_vs_nonpoised_p": meth_p,
                    "med_basal_low_poised": round(float(low_poised["basal_score"].median()), 3),
                    "med_basal_low_nonpoised": round(float(low_nonpoised["basal_score"].median()), 3),
                    "basal_poised_vs_nonpoised_p": basal_p,
                }
            )

        # 6. Subtypes & Driver Mutations vs CLDN18 + Poised Subgroup
        if "SUBTYPE" in piv.columns and piv["SUBTYPE"].notna().any():
            for st, sdf in piv.dropna(subset=["SUBTYPE"]).groupby("SUBTYPE"):
                if len(sdf) < 5:
                    continue
                subtype_mut_rows.append(
                    {
                        "cancer": cancer,
                        "category": "SUBTYPE",
                        "group": str(st),
                        "n": len(sdf),
                        "med_cldn18_rsem": round(float(sdf["CLDN18"].median()), 1),
                        "mean_poised_tf_z": round(float(sdf["poised_tf_score"].mean()), 3),
                        "pct_high_eligible": round(100 * (sdf["patient_group"] == "CLDN18_High_Eligible").mean(), 1),
                        "pct_low_poised": round(100 * (sdf["patient_group"] == "CLDN18_Low_Poised_Targetable").mean(), 1),
                        "pct_low_nonpoised": round(100 * (sdf["patient_group"] == "CLDN18_Low_NonPoised_Basal").mean(), 1),
                        "mwu_p_vs_rest": float(mannwhitneyu(sdf["CLDN18_log2"], piv[piv["SUBTYPE"] != st]["CLDN18_log2"]).pvalue),
                    }
                )
        for mg in MUT_GENES:
            col = f"MUT_{mg}"
            if col not in piv.columns:
                continue
            mut_df = piv[piv[col] == 1]
            wt_df = piv[piv[col] == 0]
            if len(mut_df) < 5:
                continue
            subtype_mut_rows.append(
                {
                    "cancer": cancer,
                    "category": "MUTATION",
                    "group": f"{mg}_mut",
                    "n": len(mut_df),
                    "med_cldn18_rsem": round(float(mut_df["CLDN18"].median()), 1),
                    "mean_poised_tf_z": round(float(mut_df["poised_tf_score"].mean()), 3),
                    "pct_high_eligible": round(100 * (mut_df["patient_group"] == "CLDN18_High_Eligible").mean(), 1),
                    "pct_low_poised": round(100 * (mut_df["patient_group"] == "CLDN18_Low_Poised_Targetable").mean(), 1),
                    "pct_low_nonpoised": round(100 * (mut_df["patient_group"] == "CLDN18_Low_NonPoised_Basal").mean(), 1),
                    "mwu_p_vs_rest": float(mannwhitneyu(mut_df["CLDN18_log2"], wt_df["CLDN18_log2"]).pvalue),
                }
            )

    full_df = pd.concat(all_patient_dfs, ignore_index=True)
    full_df.to_parquet(DATA_DIR / "tcga_paad_stad_luad_patients.parquet", index=False)

    corr_df = pd.DataFrame(corr_rows)
    corr_df.to_csv(RESULTS_DIR / "tcga_tf_cldn18_correlations.csv", index=False)

    subg_df = pd.DataFrame(subgroup_rows)
    subg_df.to_csv(RESULTS_DIR / "tcga_patient_subgroups_summary.csv", index=False)

    rppa_df_out = pd.DataFrame(rppa_rows)
    rppa_df_out.to_csv(RESULTS_DIR / "tcga_rppa_cldn18_correlations.csv", index=False)

    sm_df_out = pd.DataFrame(subtype_mut_rows)
    sm_df_out.to_csv(RESULTS_DIR / "tcga_subtypes_and_mutations.csv", index=False)

    # Print key findings!
    print("\n================ KEY TCGA REAL HUMAN TUMOR RESULTS ================")
    print("\n--- A. Tissue-Specific TF Grammar: PAAD vs STAD vs LUAD (Spearman rho with CLDN18) ---")
    key_feats = ["poised_tf_score", "FOXA2", "HNF1B", "GATA6", "KLF5", "GATA4", "HNF4A", "FOXA1", "HNF1A", "JUN", "FOS", "NKX2-1", "CLDN18_meth_beta", "basal_score", "pi3k_akt_mtor_score", "rock_score", "EPAS1", "ROCK1", "ROCK2", "MTOR", "AKT1", "PIK3CA"]
    piv_c = corr_df[corr_df["feature"].isin(key_feats)].pivot(index="feature", columns="cancer", values="spearman_rho").reindex(key_feats)
    piv_p = corr_df[corr_df["feature"].isin(key_feats)].pivot(index="feature", columns="cancer", values="fdr").reindex(key_feats)
    merged = pd.DataFrame(index=key_feats)
    for c in ["PAAD", "STAD", "LUAD"]:
        merged[f"{c}_rho"] = piv_c[c].round(3)
        merged[f"{c}_fdr"] = piv_p[c].map(lambda x: f"{x:.2e}" if pd.notna(x) else "NA")
    print(merged.to_string())

    print("\n--- B. REAL HUMAN PATIENT STRATIFICATION (35% Clinical CLDN18-High Cutoff) ---")
    s35 = subg_df[subg_df["eligible_cutoff_pct"] == 35]
    print(s35[["cancer", "n_total", "pct_high_eligible", "pct_all_low_poised", "pct_ineligible_who_are_poised", "pct_all_low_nonpoised", "med_cldn18_low_poised", "med_cldn18_low_nonpoised", "med_meth_high", "med_meth_low_poised", "med_meth_low_nonpoised", "meth_poised_vs_nonpoised_p", "basal_poised_vs_nonpoised_p"]].to_string(index=False))

    print("\n--- C. RPPA PROTEOMICS vs CLDN18 (PAAD & STAD) ---")
    print(rppa_df_out[rppa_df_out["cancer"].isin(["PAAD", "STAD"])].sort_values(["cancer", "spearman_rho"]).to_string(index=False))

    print("\n--- D. SUBTYPES & DRIVER MUTATIONS (PAAD & STAD) ---")
    print(sm_df_out[sm_df_out["cancer"].isin(["PAAD", "STAD"])].to_string(index=False))


if __name__ == "__main__":
    main()
