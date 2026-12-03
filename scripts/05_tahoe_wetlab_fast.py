"""Step 5A (Fast Local Stream): Extract real wet-lab Tahoe-100M DESeq2 results for CLDN18 + 11 AlphaGenome TFs.

Downloads targeted parquet shards cleanly in single-stream curl calls (4 workers),
filters to CLDN18 + AlphaGenome TF genes locally via PyArrow, and immediately removes
the raw temporary shard to keep disk usage near zero.
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import pyarrow.compute as pc
import pyarrow.parquet as pq

PROJECT_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

TARGET_GENES = ["CLDN18", "FOXA1", "FOXA2", "GATA4", "GATA6", "HNF1A", "HNF1B", "HNF4A", "FOS", "JUN", "KLF5", "NKX2-1"]


def fetch_and_filter(sh: int) -> pd.DataFrame | None:
    url = f"https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/pseudobulk_differential_expression/train-{sh:05d}-of-01026.parquet"
    tmp_path = f"/tmp/tahoe_de_sh_{sh}.parquet"
    try:
        subprocess.run(
            ["curl", "-sL", "--fail", "--max-time", "180", url, "-o", tmp_path],
            check=True,
        )
        tbl = pq.read_table(
            tmp_path,
            columns=[
                "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat",
                "pvalue", "padj", "plate", "n_cells_trt", "n_cells_ctrl",
                "Cell_Name_Vevo", "Cell_ID_Cellosaur", "drug", "concentration",
            ],
        )
        mask = pc.is_in(tbl["gene_name"], value_set=pc.cast(TARGET_GENES, tbl["gene_name"].type))
        df = tbl.filter(mask).to_pandas()
        df["shard"] = sh
        return df
    except Exception as e:
        print(f"  [warn] shard {sh}: {e}", file=sys.stderr)
        return None
    finally:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)


def main() -> None:
    shards = [int(x) for x in sys.argv[1:]]
    tag = os.environ.get("OUT_TAG", "pilot")
    print(f"Fetching {len(shards)} Tahoe-100M wet-lab DE shards (tag={tag})...")
    dfs = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(fetch_and_filter, sh): sh for sh in shards}
        done = 0
        for fut in as_completed(futs):
            done += 1
            res = fut.result()
            if res is not None and len(res) > 0:
                dfs.append(res)
            if done % 5 == 0 or done == len(shards):
                print(f"  Done {done}/{len(shards)} shards (rows so far: {sum(len(d) for d in dfs):,})", flush=True)

    if not dfs:
        print("No data retrieved.")
        return
    full = pd.concat(dfs, ignore_index=True)
    out_p = RESULTS_DIR / f"tahoe_wetlab_{tag}.parquet"
    full.to_parquet(out_p, index=False)

    cldn = full[full["gene_name"] == "CLDN18"].copy()
    cldn.to_csv(RESULTS_DIR / f"tahoe_wetlab_{tag}_cldn18.csv", index=False)

    print(f"\n=== WET-LAB TAHOE-100M BASELINE CLDN18 ACROSS SCANNED CELL LINES (tag={tag}) ===")
    bm = cldn.groupby("Cell_Name_Vevo", as_index=False).agg(
        n_tests=("drug", "count"),
        med_baseMean=("baseMean", "median"),
        max_baseMean=("baseMean", "max"),
        n_sig_up=("padj", lambda s: int(((s < 0.05) & (cldn.loc[s.index, "log2FoldChange"] > 1.0) & (cldn.loc[s.index, "n_cells_trt"] >= 50)).sum())),
        n_sig_dn=("padj", lambda s: int(((s < 0.05) & (cldn.loc[s.index, "log2FoldChange"] < -1.0) & (cldn.loc[s.index, "n_cells_trt"] >= 50)).sum())),
    ).sort_values("med_baseMean", ascending=False)
    print(bm.to_string(index=False))

    sig = cldn[(cldn["padj"] < 0.05) & (cldn["log2FoldChange"] > 1.0) & (cldn["n_cells_trt"] >= 50)].sort_values("log2FoldChange", ascending=False)
    print(f"\n=== TOP 35 WET-LAB CLDN18-INDUCING DRUGS (padj < 0.05, LFC > 1.0, n_cells >= 50) [total={len(sig)}] ===")
    if len(sig):
        print(sig[["Cell_Name_Vevo", "drug", "concentration", "baseMean", "log2FoldChange", "padj", "n_cells_trt"]].head(35).to_string(index=False))


if __name__ == "__main__":
    main()
