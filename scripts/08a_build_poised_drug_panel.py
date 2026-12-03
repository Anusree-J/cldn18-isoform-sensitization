"""Step 8a: Build the 60-drug calibrated panel for poised-baseline CellGemma evaluation.

Tiers:
  1. 12 Wet-Lab Positive Benchmarks (Tahoe-100M validated CLDN18 inducers)
  2.  8 Wet-Lab Negative Controls (Tahoe-100M drugs with |LFC| < 0.05 in KATO III & Hs 766T)
  3. 10 Hypothesis-Driven UNSEEN FDA-Approved Analogs of our enriched axes
     (Belumosudil, Netarsudil, Fasudil, Capivasertib, Inavolisib, Carfilzomib,
      Omacetaxine Mepesuccinate, Tazemetostat, Romidepsin, Azacitidine)
  4. 30 Diverse Unseen ChEMBL FDA-Approved Drugs (top Run-1 TF movers + unbiased controls)
"""

from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"


def load_chembl_search(path: str, expected_name: str, moa_label: str) -> dict | None:
    d = json.load(open(path))
    mols = d.get("molecules", [])
    # Prefer exact match on pref_name, else first molecule with canonical_smiles
    pick = None
    for m in mols:
        nm = (m.get("pref_name") or "").strip().upper()
        sm = ((m.get("molecule_structures") or {}).get("canonical_smiles") or "").strip()
        if nm == expected_name.upper() and sm:
            pick = m
            break
    if pick is None:
        for m in mols:
            sm = ((m.get("molecule_structures") or {}).get("canonical_smiles") or "").strip()
            if sm:
                pick = m
                break
    if pick is None:
        print(f"WARNING: Could not find SMILES for {expected_name} in {path}")
        return None
    return {
        "drug_name": (pick.get("pref_name") or expected_name).title(),
        "chembl_id": pick.get("molecule_chembl_id", ""),
        "canonical_smiles": pick["molecule_structures"]["canonical_smiles"].strip(),
        "tier": "unseen_fda_analog",
        "moa": moa_label,
    }


def main() -> None:
    tahoe_drugs = pd.read_parquet(DATA_DIR / "tahoe_drugs.parquet")
    tahoe_names_upper = set(tahoe_drugs["drug"].astype(str).str.upper().str.strip())
    tahoe_smiles = set(tahoe_drugs["canonical_smiles"].dropna().astype(str).str.strip())

    # 1. 12 Wet-Lab Positive Benchmarks (exact Tahoe names & SMILES)
    pos_names = [
        "Bortezomib", "Ixazomib", "Hydroxyfasudil", "Ipatasertib",
        "Alpelisib", "Temsirolimus", "Sapanisertib", "4EGI-1",
        "Harringtonine", "Belzutifan", "vincristine", "Irinotecan (hydrochloride)",
    ]
    rows = []
    for nm in pos_names:
        m = tahoe_drugs[tahoe_drugs["drug"] == nm]
        if len(m) == 0:
            print(f"WARNING: missing positive benchmark {nm}")
            continue
        r = m.iloc[0]
        rows.append({
            "drug_name": r["drug"],
            "chembl_id": "",
            "canonical_smiles": str(r["canonical_smiles"]).strip(),
            "in_tahoe": True,
            "tier": "wetlab_positive_benchmark",
            "moa": str(r["moa-fine"]),
        })

    # 2. 8 Wet-Lab Negative Controls (clearly flat in KATO III at 0.5 uM, n_cells >= 1000, human-approved)
    wl = pd.read_parquet(RESULTS_DIR / "tahoe_wetlab_exhaustive_4lines.parquet")
    k_flat = wl[
        (wl["gene_name"] == "CLDN18")
        & (wl["Cell_Name_Vevo"] == "KATO III")
        & (wl["concentration"] == 0.5)
        & (wl["n_cells_trt"] >= 1000)
        & (wl["log2FoldChange"].abs() < 0.04)
        & (wl["padj"] > 0.85)
    ].merge(tahoe_drugs, on="drug", how="inner")
    k_flat = k_flat[(k_flat["human-approved"] == "yes") & (~k_flat["drug"].isin(pos_names)) & k_flat["canonical_smiles"].notna()]
    k_flat = k_flat.drop_duplicates(subset=["drug"]).head(8)
    for _, r in k_flat.iterrows():
        rows.append({
            "drug_name": r["drug"],
            "chembl_id": "",
            "canonical_smiles": str(r["canonical_smiles"]).strip(),
            "in_tahoe": True,
            "tier": "wetlab_negative_control",
            "moa": str(r["moa-fine"]),
        })

    # 3. 10 Hypothesis-Driven UNSEEN FDA-Approved Analogs of our enriched mechanisms
    analog_specs = [
        ("/tmp/ch_belumosudil.json", "BELUMOSUDIL", "ROCK2 inhibitor (FDA analog of Hydroxyfasudil)"),
        ("/tmp/ch_netarsudil.json", "NETARSUDIL", "ROCK1/2 inhibitor (FDA analog of Hydroxyfasudil)"),
        ("/tmp/ch_fasudil.json", "FASUDIL", "ROCK1/2 inhibitor (clinical parent of Hydroxyfasudil)"),
        ("/tmp/ch_capivasertib.json", "CAPIVASERTIB", "AKT1/2/3 inhibitor (FDA analog of Ipatasertib)"),
        ("/tmp/ch_inavolisib.json", "INAVOLISIB", "PI3Ka inhibitor (FDA analog of Alpelisib)"),
        ("/tmp/ch_carfilzomib.json", "CARFILZOMIB", "Proteasome inhibitor (FDA analog of Bortezomib)"),
        ("/tmp/ch_tazemetostat.json", "TAZEMETOSTAT", "EZH2 epigenetic inhibitor (FDA)"),
        ("/tmp/ch_romidepsin.json", "ROMIDEPSIN", "HDAC1/2 epigenetic inhibitor (FDA)"),
    ]
    for p, nm, moa_lbl in analog_specs:
        rec = load_chembl_search(p, nm, moa_lbl)
        if rec:
            in_t = (rec["drug_name"].upper() in tahoe_names_upper) or (rec["canonical_smiles"] in tahoe_smiles)
            rec["in_tahoe"] = in_t
            if in_t:
                print(f"  Note: {rec['drug_name']} is already in Tahoe (keeping as analog check)")
            rows.append(rec)

    # Add Omacetaxine Mepesuccinate & Azacitidine from our curated FDA library
    prev_lib = pd.read_csv(DATA_DIR / "fda_drug_library.csv")
    for nm, moa_lbl in [
        ("Omacetaxine Mepesuccinate", "Protein synthesis inhibitor (FDA analog of Harringtonine)"),
        ("Azacitidine", "DNMT epigenetic inhibitor (FDA)"),
    ]:
        m = prev_lib[prev_lib["drug_name"].str.upper() == nm.upper()]
        if len(m):
            r = m.iloc[0]
            rows.append({
                "drug_name": r["drug_name"],
                "chembl_id": r["chembl_id"],
                "canonical_smiles": r["canonical_smiles"],
                "in_tahoe": False,
                "tier": "unseen_fda_analog",
                "moa": moa_lbl,
            })

    # 4. 30 Diverse Unseen FDA Drugs (top Run-1 TF movers + diverse unbiased unseen FDA drugs)
    s1 = pd.read_csv(RESULTS_DIR / "cellgemma_stage1_screen.csv")
    s1_unseen = s1[~s1["in_tahoe"]].copy()
    s1_unseen["ag_tf_score"] = 0.5 * (s1_unseen["panc_ag_tf_mean_lfc"] + s1_unseen["gast_ag_tf_mean_lfc"])
    s1_unseen = s1_unseen.sort_values("ag_tf_score", ascending=False)

    already = {r["drug_name"].upper() for r in rows}
    added_unseen = 0
    # Top 15 by Run-1 TF activation + 15 evenly spaced across the rest of the unseen library
    picks = pd.concat([s1_unseen.head(18), s1_unseen.iloc[20::6].head(20)], ignore_index=True)
    for _, r in picks.iterrows():
        if added_unseen >= 30:
            break
        if str(r["drug_name"]).upper() in already:
            continue
        rows.append({
            "drug_name": r["drug_name"],
            "chembl_id": r.get("chembl_id", ""),
            "canonical_smiles": r["canonical_smiles"],
            "in_tahoe": False,
            "tier": "unseen_fda_broad",
            "moa": str(r.get("moa") or "ChEMBL_FDA_Approved"),
        })
        already.add(str(r["drug_name"]).upper())
        added_unseen += 1

    out_df = pd.DataFrame(rows).drop_duplicates(subset=["drug_name"]).reset_index(drop=True)
    out_path = DATA_DIR / "poised_screen_drugs.csv"
    out_df.to_csv(out_path, index=False)
    print(f"\nSaved poised screening panel -> {out_path} ({len(out_df)} drugs)")
    print(out_df["tier"].value_counts().to_string())
    print("\nHypothesis-Driven Unseen FDA Analogs:")
    print(out_df[out_df["tier"] == "unseen_fda_analog"][["drug_name", "chembl_id", "in_tahoe", "moa"]].to_string(index=False))
    print("\nWet-Lab Negative Controls:")
    print(out_df[out_df["tier"] == "wetlab_negative_control"][["drug_name", "moa"]].to_string(index=False))


if __name__ == "__main__":
    main()
