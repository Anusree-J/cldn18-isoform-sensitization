"""Step 3: Build a clean, deduplicated FDA-approved small-molecule drug library for CellGemma screening.

Combines:
  1. Unseen FDA-approved small molecules from ChEMBL (not present in Tahoe-100M)
     spanning modern targeted therapies (2010+), classic 2000-2009 drugs, and
     established pharmacopoeia.
  2. Tahoe-100M calibration & positive-control drugs (including HDACi, retinoids,
     MEK/ERK, PI3K/mTOR, proteasome, glucocorticoid, and kinase inhibitors) so we
     can benchmark CellGemma directly against Tahoe-100M wet-lab ground truth.
"""

from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"


def load_chembl_batch(path: Path, source_tag: str) -> list[dict]:
    d = json.load(open(path))
    rows = []
    for m in d.get("molecules", []):
        name = (m.get("pref_name") or "").strip()
        struct = m.get("molecule_structures") or {}
        smiles = (struct.get("canonical_smiles") or "").strip()
        props = m.get("molecule_properties") or {}
        mw = props.get("full_mwt")
        try:
            mw_f = float(mw) if mw is not None else None
        except Exception:
            mw_f = None
        if not name or not smiles:
            continue
        # Exclude inorganic salts/metals/huge biologics; keep clean small-molecule drugs (MW 150-900)
        if mw_f is not None and (mw_f < 150 or mw_f > 900):
            continue
        # Skip multi-salt mixtures with >2 fragments unless simple salt
        if smiles.count(".") > 1:
            continue
        rows.append(
            {
                "drug_name": name.title(),
                "drug_name_upper": name.upper(),
                "chembl_id": m.get("molecule_chembl_id", ""),
                "canonical_smiles": smiles,
                "first_approval": m.get("first_approval"),
                "mw": mw_f,
                "oral": bool(m.get("oral")),
                "source": source_tag,
            }
        )
    return rows


def main() -> None:
    tahoe_df = pd.read_parquet(DATA_DIR / "tahoe_drugs.parquet")
    tahoe_names_upper = set(tahoe_df["drug"].astype(str).str.upper().str.strip())
    tahoe_smiles = set(tahoe_df["canonical_smiles"].dropna().astype(str).str.strip())

    # 1. Load all ChEMBL FDA batches
    chembl_rows = []
    for fn, tag in [
        ("chembl_fda_modern_2010plus.json", "chembl_2010plus"),
        ("chembl_fda_2000_2009.json", "chembl_2000_2009"),
        ("chembl_fda_drugs_batch1.json", "chembl_classic"),
    ]:
        chembl_rows.extend(load_chembl_batch(DATA_DIR / fn, tag))

    cdf = pd.DataFrame(chembl_rows).drop_duplicates(subset=["drug_name_upper"]).drop_duplicates(subset=["canonical_smiles"])
    cdf["in_tahoe"] = cdf["drug_name_upper"].isin(tahoe_names_upper) | cdf["canonical_smiles"].isin(tahoe_smiles)
    cdf["moa"] = "ChEMBL_FDA_Approved"

    print(f"Total clean ChEMBL FDA small molecules: {len(cdf)} (unseen in Tahoe: {(~cdf['in_tahoe']).sum()}, in Tahoe: {cdf['in_tahoe'].sum()})")

    # Prioritize diverse, oral/systemic UNSEEN FDA drugs (heavy weight on modern targeted & 2000-2009 epigenetic/kinase/nuclear-receptor drugs)
    unseen = cdf[~cdf["in_tahoe"]].copy()
    # Select up to 60 from 2010+, 50 from 2000-2009, 20 from classic = 130 unseen FDA drugs
    # Prefer drugs with well-known pharmacological activity (non-diagnostic/contrast, oral preferred)
    skip_pat = r"GADOLINIUM|IOHEXOL|IOPAMIDOL|TECHNETIUM|FLUORODEOXY|DIAGNOSTIC|VACCINE|SULFAMETHOX|AMOXICILLIN|CEPHAL|PENICILLIN"
    unseen = unseen[~unseen["drug_name_upper"].str.contains(skip_pat, regex=True)]

    pick_modern = unseen[unseen["source"] == "chembl_2010plus"].head(60)
    pick_2000s = unseen[unseen["source"] == "chembl_2000_2009"].head(50)
    pick_classic = unseen[unseen["source"] == "chembl_classic"].head(20)
    unseen_panel = pd.concat([pick_modern, pick_2000s, pick_classic], ignore_index=True)

    # 2. Add 30 high-signal Tahoe-100M calibration / positive-control approved drugs
    t_app = tahoe_df[(tahoe_df["human-approved"] == "yes") & tahoe_df["canonical_smiles"].notna()].copy()
    # Pick diverse MOAs (HDAC, Retinoic, MEK, MAPK, EGFR, MTOR, PI3K, JAK, CDK, Glucocorticoid, GSK3, Proteasome, DNA)
    priority_drugs = [
        "Panobinostat", "Vorinostat", "Belinostat", "Entinostat", "Romidepsin",
        "Trametinib", "Cobimetinib", "Selumetinib", "Binimetinib",
        "Tretinoin", "Bexarotene", "Adapalene", "Isotretinoin",
        "Dexamethasone", "Hydrocortisone", "Prednisolone",
        "Everolimus", "Sirolimus", "Temsirolimus", "Alpelisib",
        "Bortezomib", "Carfilzomib", "Palbociclib", "Abemaciclib",
        "Erlotinib", "Afatinib", "Osimertinib", "Dasatinib", "Imatinib",
        "Ruxolitinib", "Tofacitinib", "Decitabine", "Azacitidine",
        "Metformin", "Simvastatin", "Atorvastatin", "Celecoxib",
        "Lithium", "Valproic acid", "Rosiglitazone", "Pioglitazone",
    ]
    t_match = t_app[t_app["drug"].str.lower().isin([p.lower() for p in priority_drugs])].copy()
    # Top up from remaining diverse MOA Tahoe drugs to reach 35 calibration drugs
    if len(t_match) < 35:
        rem = t_app[~t_app["drug"].isin(t_match["drug"]) & (t_app["moa-fine"] != "unclear")]
        rem_div = rem.groupby("moa-fine", group_keys=False).head(2)
        t_match = pd.concat([t_match, rem_div.head(35 - len(t_match))], ignore_index=True)

    cal_rows = []
    for _, r in t_match.iterrows():
        cal_rows.append(
            {
                "drug_name": str(r["drug"]).strip(),
                "drug_name_upper": str(r["drug"]).strip().upper(),
                "chembl_id": "",
                "canonical_smiles": str(r["canonical_smiles"]).strip(),
                "first_approval": None,
                "mw": None,
                "oral": True,
                "source": "tahoe_calibration",
                "in_tahoe": True,
                "moa": str(r.get("moa-fine") or "Tahoe_Approved"),
            }
        )
    cal_df = pd.DataFrame(cal_rows)

    full = pd.concat([cal_df, unseen_panel], ignore_index=True)
    full = full.drop_duplicates(subset=["drug_name_upper"]).drop_duplicates(subset=["canonical_smiles"]).reset_index(drop=True)
    out_path = DATA_DIR / "fda_drug_library.csv"
    full.to_csv(out_path, index=False)
    print(f"\nSaved curated drug screening library -> {out_path}")
    print(f"Total drugs: {len(full)} | Calibration (in_tahoe=True): {full['in_tahoe'].sum()} | Novel Unseen FDA (in_tahoe=False): {(~full['in_tahoe']).sum()}")
    print("\nSample calibration drugs:", full[full["in_tahoe"]]["drug_name"].tolist()[:15])
    print("Sample unseen modern FDA drugs:", full[~full["in_tahoe"]]["drug_name"].tolist()[:20])


if __name__ == "__main__":
    main()
