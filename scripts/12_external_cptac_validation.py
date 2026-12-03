"""Step 12: Independent External Validation in CPTAC-PDAC (Mass-Spec Protein + RNA + Methylation)
and OncoSG-STAD (Independent Gastric Cohort) via cBioPortal REST API.

Outputs:
  - data/cptac_pdac_protein_rna.parquet
  - results/external_cohort_validation.csv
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

GENES = [
    "CLDN18", "NKX2-1",
    "GATA4", "GATA6", "HNF1B", "FOXA2", "KLF5", "HNF4A", "FOXA1", "HNF1A", "JUN", "FOS",
    "EPAS1", "ROCK1", "ROCK2", "MTOR", "AKT1", "AKT2", "PIK3CA", "EIF4EBP1", "EIF4E", "PSMB5",
    "EPCAM", "KRT8", "KRT18", "KRT19",
]


def curl_json(url: str, payload: dict | list | None = None):
    cmd = ["curl", "-sS", "--max-time", "45"]
    if payload is not None:
        cmd += ["-X", "POST", "-H", "Content-Type: application/json", "-d", json.dumps(payload)]
    cmd.append(url)
    return json.loads(subprocess.check_output(cmd, timeout=60))


def zscore(s: pd.Series) -> pd.Series:
    std = s.std(ddof=0)
    return (s - s.mean()) / std if pd.notna(std) and std > 0 else pd.Series(0.0, index=s.index)


def partial_spearman(x: pd.Series, y: pd.Series, z: pd.Series) -> tuple[float, float, int]:
    sub = pd.DataFrame({"x": x, "y": y, "z": z}).dropna()
    if len(sub) < 12:
        return np.nan, np.nan, len(sub)
    rx, ry, rz = sub["x"].rank(), sub["y"].rank(), sub["z"].rank()
    res_x = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
    res_y = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
    rho, p = spearmanr(res_x, res_y)
    return float(rho), float(p), len(sub)


def main() -> None:
    g_resp = curl_json("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", GENES)
    s2e = {g["hugoGeneSymbol"]: int(g["entrezGeneId"]) for g in g_resp}
    e2s = {v: k for k, v in s2e.items()}

    # 1. CPTAC-PDAC (Cell 2021, n=140): mRNA + Mass-Spec Protein + EPIC Methylation
    study = "paad_cptac_2021"
    slists = [s["sampleListId"] for s in curl_json(f"https://www.cbioportal.org/api/studies/{study}/sample-lists")]
    print("CPTAC sample lists:", slists)

    mrna_raw = curl_json(
        f"https://www.cbioportal.org/api/molecular-profiles/{study}_mrna/molecular-data/fetch",
        {"sampleListId": f"{study}_rna_seq_v2_mrna", "entrezGeneIds": list(s2e.values())},
    )
    mrna_df = pd.DataFrame(
        [{"sampleId": r["sampleId"], "gene": e2s[int(r["entrezGeneId"])], "val": float(r["value"])}
         for r in mrna_raw if r.get("value") is not None and int(r["entrezGeneId"]) in e2s]
    )
    piv_m = mrna_df.pivot_table(index="sampleId", columns="gene", values="val", aggfunc="mean")
    piv_m.columns = [f"RNA_{c}" for c in piv_m.columns]

    prot_raw = curl_json(
        f"https://www.cbioportal.org/api/molecular-profiles/{study}_protein_quantification/molecular-data/fetch",
        {"sampleListId": f"{study}_protein_quantification", "entrezGeneIds": list(s2e.values())},
    )
    prot_df = pd.DataFrame(
        [{"sampleId": r["sampleId"], "gene": e2s[int(r["entrezGeneId"])], "val": float(r["value"])}
         for r in prot_raw if r.get("value") is not None and int(r["entrezGeneId"]) in e2s]
    )
    piv_p = prot_df.pivot_table(index="sampleId", columns="gene", values="val", aggfunc="mean")
    piv_p.columns = [f"PROT_{c}" for c in piv_p.columns]

    # EPIC methylation for CLDN18
    meth_raw = curl_json(
        f"https://www.cbioportal.org/api/molecular-profiles/{study}_methylation_epic/molecular-data/fetch",
        {"sampleListId": f"{study}_custom_methylation", "entrezGeneIds": [s2e["CLDN18"]]},
    )
    meth_df = pd.DataFrame(
        [{"sampleId": r["sampleId"], "CLDN18_meth_epic": float(r["value"])} for r in meth_raw if r.get("value") is not None]
    ).drop_duplicates("sampleId")

    cptac = piv_m.reset_index().merge(piv_p.reset_index(), on="sampleId", how="outer").merge(meth_df, on="sampleId", how="left")
    cptac["GI4_RNA"] = pd.concat([zscore(cptac[f"RNA_{g}"]) for g in ["GATA4", "GATA6", "HNF1B", "FOXA2"] if f"RNA_{g}" in cptac.columns], axis=1).mean(axis=1)
    cptac["EPI_RNA"] = pd.concat([zscore(cptac[f"RNA_{g}"]) for g in ["EPCAM", "KRT8", "KRT18", "KRT19"] if f"RNA_{g}" in cptac.columns], axis=1).mean(axis=1)
    cptac.to_parquet(DATA_DIR / "cptac_pdac_protein_rna.parquet", index=False)

    print(f"\n=== CPTAC-PDAC (Cell 2021): n={len(cptac)} | CLDN18 Protein n={cptac['PROT_CLDN18'].notna().sum()} | CLDN18 RNA n={cptac['RNA_CLDN18'].notna().sum()} ===")
    print("Proteins detected in CPTAC:", sorted([c.replace("PROT_", "") for c in cptac.columns if c.startswith("PROT_")]))

    out_rows = []
    for target_col, target_lbl in [("PROT_CLDN18", "CLDN18_MassSpec_Protein"), ("RNA_CLDN18", "CLDN18_RNA")]:
        if target_col not in cptac.columns:
            continue
        for feat_col, feat_lbl in [
            ("RNA_CLDN18", "CLDN18_RNA"),
            ("GI4_RNA", "GI4_TF_Score_RNA"),
            ("RNA_GATA4", "GATA4_RNA"),
            ("RNA_GATA6", "GATA6_RNA"),
            ("RNA_HNF1B", "HNF1B_RNA"),
            ("RNA_FOXA2", "FOXA2_RNA"),
            ("RNA_KLF5", "KLF5_RNA"),
            ("RNA_NKX2-1", "NKX2-1_RNA_LungCtrl"),
            ("RNA_EPAS1", "EPAS1_RNA"),
            ("RNA_ROCK2", "ROCK2_RNA"),
            ("RNA_MTOR", "MTOR_RNA"),
            ("PROT_GATA6", "GATA6_Protein"),
            ("PROT_FOXA2", "FOXA2_Protein"),
            ("PROT_HNF1B", "HNF1B_Protein"),
            ("PROT_KLF5", "KLF5_Protein"),
            ("PROT_ROCK2", "ROCK2_Protein"),
            ("PROT_MTOR", "MTOR_Protein"),
            ("PROT_EIF4EBP1", "EIF4EBP1_Protein"),
            ("CLDN18_meth_epic", "CLDN18_EPIC_Methylation"),
        ]:
            if feat_col not in cptac.columns or feat_col == target_col:
                continue
            sub = cptac[[target_col, feat_col]].dropna()
            if len(sub) < 15:
                continue
            rho, p = spearmanr(sub[target_col], sub[feat_col])
            pr, pp, _ = partial_spearman(cptac[target_col], cptac[feat_col], cptac["EPI_RNA"])
            out_rows.append(
                {
                    "cohort": "CPTAC_PDAC_2021",
                    "target": target_lbl,
                    "feature": feat_lbl,
                    "n": len(sub),
                    "raw_rho": round(float(rho), 4),
                    "raw_p": float(p),
                    "purity_adj_rho": round(float(pr), 4) if pd.notna(pr) else np.nan,
                    "purity_adj_p": float(pp) if pd.notna(pp) else np.nan,
                }
            )

    # 2. Also check independent OncoSG Gastric Cancer (stad_oncosg_2018) if mRNA profile exists!
    try:
        sg_profs = [p["molecularProfileId"] for p in curl_json("https://www.cbioportal.org/api/studies/stad_oncosg_2018/molecular-profiles")]
        print("\nOncoSG-STAD profiles:", sg_profs)
        mrna_p = next((p for p in sg_profs if "mrna" in p.lower() and "zscore" not in p.lower()), None)
        if mrna_p:
            sg_slists = [s["sampleListId"] for s in curl_json("https://www.cbioportal.org/api/studies/stad_oncosg_2018/sample-lists")]
            slist = mrna_p if mrna_p in sg_slists else "stad_oncosg_2018_all"
            sg_raw = curl_json(
                f"https://www.cbioportal.org/api/molecular-profiles/{mrna_p}/molecular-data/fetch",
                {"sampleListId": slist, "entrezGeneIds": list(s2e.values())},
            )
            sg_df = pd.DataFrame(
                [{"sampleId": r["sampleId"], "gene": e2s[int(r["entrezGeneId"])], "val": float(r["value"])}
                 for r in sg_raw if r.get("value") is not None and int(r["entrezGeneId"]) in e2s]
            )
            sg = sg_df.pivot_table(index="sampleId", columns="gene", values="val", aggfunc="mean").reset_index()
            sg["GI4_RNA"] = pd.concat([zscore(sg[g]) for g in ["GATA4", "GATA6", "HNF1B", "FOXA2"] if g in sg.columns], axis=1).mean(axis=1)
            sg["EPI_RNA"] = pd.concat([zscore(sg[g]) for g in ["EPCAM", "KRT8", "KRT18", "KRT19"] if g in sg.columns], axis=1).mean(axis=1)
            print(f"OncoSG-STAD RNA n={len(sg)}")
            for fcol, flbl in [("GI4_RNA", "GI4_TF_Score_RNA"), ("GATA4", "GATA4_RNA"), ("GATA6", "GATA6_RNA"), ("HNF1B", "HNF1B_RNA"), ("FOXA2", "FOXA2_RNA"), ("NKX2-1", "NKX2-1_RNA_LungCtrl"), ("ROCK2", "ROCK2_RNA"), ("EPAS1", "EPAS1_RNA"), ("MTOR", "MTOR_RNA")]:
                if fcol not in sg.columns:
                    continue
                sub = sg[["CLDN18", fcol]].dropna()
                if len(sub) < 15:
                    continue
                rho, p = spearmanr(sub["CLDN18"], sub[fcol])
                pr, pp, _ = partial_spearman(sg["CLDN18"], sg[fcol], sg["EPI_RNA"])
                out_rows.append(
                    {
                        "cohort": "OncoSG_STAD_2018",
                        "target": "CLDN18_RNA",
                        "feature": flbl,
                        "n": len(sub),
                        "raw_rho": round(float(rho), 4),
                        "raw_p": float(p),
                        "purity_adj_rho": round(float(pr), 4) if pd.notna(pr) else np.nan,
                        "purity_adj_p": float(pp) if pd.notna(pp) else np.nan,
                    }
                )
    except Exception as e:
        print("OncoSG note:", e)

    res = pd.DataFrame(out_rows)
    res.to_csv(RESULTS_DIR / "external_cohort_validation.csv", index=False)
    print("\n=== EXTERNAL COHORT VALIDATION RESULTS ===")
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
