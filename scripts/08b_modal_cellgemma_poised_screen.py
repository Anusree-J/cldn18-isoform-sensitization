"""Step 8b: Poised-Baseline CellGemma (google/cellgemma-e4b) Follow-Up Screen on Modal (4x A100-40GB).

Tests our 60-drug calibrated + unseen FDA panel (`data/poised_screen_drugs.csv`) on real Tahoe-100M
DMSO baselines with poised / active `CLDN18` expression:
  - Gastric (poised/active): KATO III (CVCL_0371)
  - Pancreas (poised):       Hs 766T (CVCL_0334), Panc 03.27 (CVCL_1635), CFPAC-1 (CVCL_1119)
  - Lung (safety control):   A549 (CVCL_0023)

Design:
  1. CPU step extracts real DMSO_TF pseudobulks across plates 1, 2, 4, 5, 6, 8 (where Hs 766T lives
     starting at plate 4) using CellGemma's exact `log1p(raw / sum * 1543.0)` scale, caching to
     Modal Volume `/cache/tahoe_dmso_poised_baselines_v2.json`.
  2. Logs exact baseline `CLDN18` expression and 1-based rank in each line's `Source:` top-1000 genes.
  3. 4x parallel A100-40GB shards run all 60 drugs x 5 lines x 0.5 uM x 2 replicates = 600 gens
     (~150 gens/shard, ~8-10 min wall clock using already-cached CellGemma weights).
  4. Saves local CSVs and prints built-in calibration metrics (12 wet-lab positives vs 8 negatives)
     plus ranked unseen FDA analog & broad candidates.

Usage:
  uv run modal run scripts/08b_modal_cellgemma_poised_screen.py
"""

from __future__ import annotations

import json
from pathlib import Path
import modal

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"

app = modal.App("cldn18-cellgemma-poised-screen")
cache_vol = modal.Volume.from_name("cellgemma-cldn18-cache", create_if_missing=True)

image = (
    modal.Image.debian_slim(python_version="3.12")
    .pip_install(
        "torch>=2.5.0",
        "transformers>=5.0.0",
        "accelerate>=1.0.0",
        "safetensors",
        "huggingface_hub",
        "pyarrow",
        "pandas",
        "numpy",
        "scipy",
        "tqdm",
    )
    .env(
        {
            "HF_HOME": "/cache/hf",
            "TOKENIZERS_PARALLELISM": "false",
        }
    )
)

MODEL_ID = "google/cellgemma-e4b"
TARGET_SUM = 1543.0
AG_CLDN18_2_TFS = ["FOXA1", "FOXA2", "GATA4", "GATA6", "HNF1A", "HNF1B", "HNF4A", "FOS", "JUN", "KLF5"]
VALIDATED_CORE_TFS = ["FOXA2", "HNF1B", "JUN", "GATA6", "KLF5"]

POISED_LINES = {
    "CVCL_0371": ("KATO III", "Gastric"),
    "CVCL_0334": ("Hs 766T", "Pancreas"),
    "CVCL_1635": ("Panc 03.27", "Pancreas"),
    "CVCL_1119": ("CFPAC-1", "Pancreas"),
    "CVCL_0023": ("A549", "Lung"),
}

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


@app.function(
    image=image,
    cpu=4.0,
    memory=16384,
    timeout=1200,
    volumes={"/cache": cache_vol},
)
def prepare_poised_dmso_baselines(force_refresh: bool = False) -> dict:
    """Extract & cache Tahoe-100M DMSO_TF pseudobulks for poised CLDN18 lines + A549."""
    import numpy as np
    import pandas as pd
    import pyarrow.parquet as pq
    from huggingface_hub import hf_hub_download

    cache_path = Path("/cache/tahoe_dmso_poised_baselines_v2.json")
    if cache_path.exists() and not force_refresh:
        payload = json.loads(cache_path.read_text())
        print(f"Loaded cached poised Tahoe-100M DMSO baselines ({len(payload['baselines'])} lines) from Modal Volume.")
        return {
            "summary_rows": payload["summary_rows"],
            "lines": list(payload["baselines"].keys()),
        }

    with open(hf_hub_download(MODEL_ID, "decoders/tahoe/mean_delta_global.json"), encoding="utf-8") as f:
        mean_deltas = {k.upper(): float(v) for k, v in json.load(f).items()}
    with open(hf_hub_download(MODEL_ID, "controls_sample.json"), encoding="utf-8") as f:
        tahoe_genes = [g.upper() for g in json.load(f)["tahoe"]["genes"]]
    gene_to_idx = {g: i for i, g in enumerate(tahoe_genes)}
    n_genes = len(tahoe_genes)

    gene_meta = pd.read_parquet(
        hf_hub_download("tahoebio/Tahoe-100M", "metadata/gene_metadata.parquet", repo_type="dataset")
    )
    tok_to_cg_idx = {
        int(row.token_id): gene_to_idx[str(row.gene_symbol).upper()]
        for row in gene_meta.itertuples(index=False)
        if str(row.gene_symbol).upper() in gene_to_idx
    }

    min_cells, max_cells = 150, 300
    accum = {cid: np.zeros(n_genes, dtype=np.float64) for cid in POISED_LINES}
    counts = {cid: 0 for cid in POISED_LINES}

    # Exact DMSO_TF shard windows across plates 4, 5, 6, 8 (containing Hs 766T + all others) and plates 1, 2
    candidate_shards = (
        list(range(945, 995))    # plate4 DMSO_TF (~962-965)
        + list(range(1185, 1235))  # plate5 DMSO_TF (~1204-1207)
        + list(range(1425, 1475))  # plate6 DMSO_TF (~1446-1449)
        + list(range(1910, 1960))  # plate8 DMSO_TF (~1930-1933)
        + list(range(220, 265))    # plate1 DMSO_TF (~236-239)
        + list(range(460, 505))    # plate2 DMSO_TF (~478-481)
        + list(range(900, 945))
        + list(range(995, 1040))
    )

    scanned_cells = 0
    dmso_shards_hit = []
    for sh in candidate_shards:
        fname = f"data/train-{sh:05d}-of-03388.parquet"
        try:
            local_p = hf_hub_download("tahoebio/Tahoe-100M", fname, repo_type="dataset")
            drugs_col = pq.read_table(local_p, columns=["drug"]).column("drug").to_pylist()
        except Exception:
            continue
        if "DMSO_TF" not in set(drugs_col):
            continue
        dmso_shards_hit.append(sh)
        df_sh = pq.read_table(local_p, columns=["drug", "cell_line_id", "genes", "expressions"]).to_pandas()
        df_dmso = df_sh[(df_sh["drug"] == "DMSO_TF") & (df_sh["cell_line_id"].isin(POISED_LINES))]
        for row in df_dmso.itertuples(index=False):
            scanned_cells += 1
            cid = row.cell_line_id
            if counts[cid] >= max_cells:
                continue
            g_toks, exprs = row.genes, row.expressions
            if len(exprs) > 0 and exprs[0] < 0:
                g_toks, exprs = g_toks[1:], exprs[1:]
            for tok, val in zip(g_toks, exprs):
                idx = tok_to_cg_idx.get(int(tok))
                if idx is not None and val > 0:
                    accum[cid][idx] += float(val)
            counts[cid] += 1
        print(f"  Hit DMSO shard {sh} | counts={counts}")
        if all(c >= min_cells for c in counts.values()):
            break

    mean_vec = np.array([mean_deltas[g] for g in tahoe_genes], dtype=np.float32)
    key_markers = ["CLDN18", "FOXA1", "FOXA2", "GATA4", "GATA6", "HNF1A", "HNF1B", "HNF4A", "FOS", "JUN", "KLF5", "NKX2-1"]
    baselines, summary_rows = {}, []
    cldn18_idx = gene_to_idx["CLDN18"]

    for cid, (name, organ) in POISED_LINES.items():
        if counts[cid] == 0:
            print(f"WARNING: 0 DMSO cells found for {name} ({cid})")
            continue
        raw = accum[cid]
        s = raw.sum()
        ctrl_expr = np.log1p(raw / s * TARGET_SUM).astype(np.float32) if s > 0 else np.zeros(n_genes, dtype=np.float32)
        base_vec = np.maximum(0.0, ctrl_expr + mean_vec).astype(np.float32)

        # Compute exact 1-based rank of CLDN18 among expressed genes in ctrl_expr
        order = np.argsort(ctrl_expr)[::-1]
        pos = int(np.where(order == cldn18_idx)[0][0]) + 1
        cldn18_val = float(ctrl_expr[cldn18_idx])
        cldn18_rank = pos if cldn18_val > 0 else -1
        in_top1000 = bool(cldn18_val > 0 and cldn18_rank <= 1000)

        baselines[name] = {
            "cell_line_id": cid,
            "organ": organ,
            "n_dmso_cells": int(counts[cid]),
            "cldn18_expr": cldn18_val,
            "cldn18_rank": cldn18_rank,
            "cldn18_in_source_top1000": in_top1000,
            "ctrl_expr": ctrl_expr.tolist(),
            "baseline": base_vec.tolist(),
        }
        rec = {
            "cell_line": name,
            "cell_line_id": cid,
            "organ": organ,
            "n_cells": int(counts[cid]),
            "cldn18_rank": cldn18_rank,
            "in_source_top1000": in_top1000,
        }
        for mk in key_markers:
            rec[mk] = round(float(ctrl_expr[gene_to_idx[mk]]), 4)
        summary_rows.append(rec)

    payload = {
        "genes": tahoe_genes,
        "baselines": baselines,
        "summary_rows": summary_rows,
        "scanned_cells": scanned_cells,
        "dmso_shards_hit": dmso_shards_hit,
    }
    cache_path.write_text(json.dumps(payload))
    cache_vol.commit()
    print(f"Cached {len(baselines)} poised baselines after scanning {scanned_cells:,} DMSO cells across {len(dmso_shards_hit)} shards.")
    return {"summary_rows": summary_rows, "lines": list(baselines.keys())}


def _load_model_and_poised_baselines():
    """Load cached CellGemma weights, Tahoe decoder, and poised DMSO baselines inside GPU container."""
    import time
    import numpy as np
    import safetensors.torch
    import torch
    from torch import nn
    from huggingface_hub import hf_hub_download
    from transformers import AutoModelForCausalLM, AutoTokenizer

    cache_vol.reload()
    base_payload = json.loads(Path("/cache/tahoe_dmso_poised_baselines_v2.json").read_text())
    tahoe_genes = base_payload["genes"]
    gene_to_idx = {g: i for i, g in enumerate(tahoe_genes)}

    baselines = {}
    for name, info in base_payload["baselines"].items():
        ctrl = np.array(info["ctrl_expr"], dtype=np.float32)
        base = np.array(info["baseline"], dtype=np.float32)

        def top_genes(v: np.ndarray, k: int = 1000) -> str:
            ranked = [tahoe_genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
            return " ".join(ranked[:k])

        baselines[name] = {
            "cell_line_id": info["cell_line_id"],
            "organ": info["organ"],
            "n_dmso_cells": info["n_dmso_cells"],
            "cldn18_expr": info["cldn18_expr"],
            "cldn18_rank": info["cldn18_rank"],
            "cldn18_in_source_top1000": info["cldn18_in_source_top1000"],
            "ctrl_expr": ctrl,
            "baseline": base,
            "source_str": top_genes(ctrl, 1000),
            "mean_str": top_genes(base, 1000),
        }

    t0 = time.time()
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    tokenizer.padding_side = "left"
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token = tokenizer.eos_token

    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID, device_map="auto", dtype=torch.bfloat16
    ).eval()
    print(f"Loaded {MODEL_ID} on {torch.cuda.get_device_name(0)} in {time.time() - t0:.1f}s")

    class ExpressionDecoder(nn.Module):
        def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
            super().__init__()
            self.input_dim = input_dim
            self.max_exp_arg = max_exp_arg
            self.bn0 = nn.BatchNorm1d(input_dim + 1)
            layers, d = [self.bn0], input_dim + 1
            for h in hidden_dims:
                layers += [nn.Linear(d, h), nn.ReLU()]
                d = h
            self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

        def forward(self, features, control_expression):
            eps, ctrl = 1e-6, control_expression.view(-1, 1)
            x = self.mlp(torch.cat([features, ctrl], dim=1))
            ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
            exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
            neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
            return torch.where(x > 0, x, neg_delta) + eps

    with open(hf_hub_download(MODEL_ID, "decoders/tahoe/config.json"), encoding="utf-8") as f:
        dec_cfg = json.load(f)
    decoder = ExpressionDecoder(dec_cfg["input_dim"], dec_cfg["hidden_dims"])
    decoder.load_state_dict(safetensors.torch.load_file(hf_hub_download(MODEL_ID, "decoders/tahoe/model.safetensors")))
    decoder.eval()
    return model, tokenizer, decoder, tahoe_genes, gene_to_idx, baselines


@app.function(
    image=image,
    gpu="A100-40GB",
    memory=32768,
    timeout=3600,
    volumes={"/cache": cache_vol},
)
def run_poised_shard(
    shard_idx: int,
    drug_records: list[dict],
    dose: str = "0.5 uM",
    n_reps: int = 2,
    batch_size: int = 12,
    max_new_tokens: int = 512,
) -> list[dict]:
    """Run one parallel A100-40GB shard (~15 drugs x 5 lines x 2 reps = 150 gens -> ~7-9 min)."""
    import time
    import numpy as np
    import torch

    t0 = time.time()
    model, tokenizer, decoder, _, gene_to_idx, baselines = _load_model_and_poised_baselines()

    active_lines = [l for l in ["KATO III", "Hs 766T", "Panc 03.27", "CFPAC-1", "A549"] if l in baselines]
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [i for i in [tokenizer.eos_token_id, eot_id] if i is not None and i >= 0]

    def format_prompt(cell_line: str, drug_name: str, smiles: str, conc_str: str) -> str:
        info = baselines[cell_line]
        pert = f"Drug name: {drug_name}\nDrug SMILES: {smiles}\nConcentration: {conc_str}"
        prompt = (
            f"{PREAMBLE}\n\n{pert}\n\n"
            f"Source: {info['source_str']}\n\n"
            f"Mean Global prediction: {info['mean_str']}\n"
            "Target: "
        )
        return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"

    def decode_text(cell_line: str, text: str) -> dict:
        tokens = text.split()
        up = list(dict.fromkeys(t[1:].upper() for t in tokens if t.startswith("+") and t[1:].upper() in gene_to_idx))
        down = list(dict.fromkeys(t[1:].upper() for t in tokens if t.startswith("-") and t[1:].upper() in gene_to_idx))
        info = baselines[cell_line]
        ctrl_expr, base_vec = info["ctrl_expr"], info["baseline"]
        residual_vec = np.zeros_like(base_vec)
        if up or down:
            task_oh = [0.0] * 7 + [1.0]
            feats, ctrl_vals, idxs = [], [], []
            for is_up, g_list in ((1.0, up), (0.0, down)):
                for rank, g in enumerate(g_list):
                    idx = gene_to_idx[g]
                    feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
                    ctrl_vals.append(float(base_vec[idx]))
                    idxs.append(idx)
            with torch.no_grad():
                deltas = decoder(torch.tensor(feats, dtype=torch.float32), torch.tensor(ctrl_vals, dtype=torch.float32))
            residual_vec[idxs] = deltas.cpu().numpy().flatten()
        pred_expr = base_vec + residual_vec
        pred_lfc = pred_expr - ctrl_expr
        c_idx = gene_to_idx["CLDN18"]

        ag_tf_up = [tf for tf in AG_CLDN18_2_TFS if tf in up]
        ag_tf_down = [tf for tf in AG_CLDN18_2_TFS if tf in down]
        core_tf_up = [tf for tf in VALIDATED_CORE_TFS if tf in up]
        ag_tf_lfcs = [float(pred_lfc[gene_to_idx[tf]]) for tf in AG_CLDN18_2_TFS]
        core_tf_lfcs = [float(pred_lfc[gene_to_idx[tf]]) for tf in VALIDATED_CORE_TFS]

        return {
            "cldn18_ctrl": float(ctrl_expr[c_idx]),
            "cldn18_pred": float(pred_expr[c_idx]),
            "cldn18_lfc": float(pred_lfc[c_idx]),
            "cldn18_up_rank": int(up.index("CLDN18") + 1) if "CLDN18" in up else -1,
            "cldn18_down_rank": int(down.index("CLDN18") + 1) if "CLDN18" in down else -1,
            "n_up": len(up),
            "n_down": len(down),
            "ag_tf_up_count": len(ag_tf_up),
            "ag_tf_down_count": len(ag_tf_down),
            "ag_tf_up_list": ",".join(ag_tf_up),
            "ag_tf_mean_lfc": float(np.mean(ag_tf_lfcs)),
            "core_tf_up_count": len(core_tf_up),
            "core_tf_mean_lfc": float(np.mean(core_tf_lfcs)),
            "foxa2_lfc": float(pred_lfc[gene_to_idx["FOXA2"]]),
            "hnf1b_lfc": float(pred_lfc[gene_to_idx["HNF1B"]]),
            "jun_lfc": float(pred_lfc[gene_to_idx["JUN"]]),
            "gata6_lfc": float(pred_lfc[gene_to_idx["GATA6"]]),
            "klf5_lfc": float(pred_lfc[gene_to_idx["KLF5"]]),
            "top15_up": ",".join(up[:15]),
        }

    meta, jobs = [], []
    for drow in drug_records:
        for line in active_lines:
            for rep in range(n_reps):
                meta.append(
                    (
                        drow["drug_name"],
                        drow.get("chembl_id", ""),
                        bool(drow["in_tahoe"]),
                        drow.get("tier", ""),
                        drow.get("moa", ""),
                        line,
                        baselines[line]["organ"],
                        dose,
                        rep,
                    )
                )
                jobs.append((line, drow["drug_name"], drow["canonical_smiles"], dose))

    out_rows = []
    for start in range(0, len(jobs), batch_size):
        chunk_jobs = jobs[start : start + batch_size]
        chunk_meta = meta[start : start + batch_size]
        prompts = [format_prompt(*j) for j in chunk_jobs]
        inputs = tokenizer(prompts, return_tensors="pt", padding=True, add_special_tokens=False).to(model.device)
        in_len = inputs["input_ids"].shape[1]
        with torch.no_grad():
            gen = model.generate(
                **inputs,
                max_new_tokens=max_new_tokens,
                do_sample=True,
                temperature=0.7,
                pad_token_id=tokenizer.pad_token_id,
                eos_token_id=eos_ids,
            )
        for b_idx, m_info in enumerate(chunk_meta):
            line = m_info[5]
            txt = tokenizer.decode(gen[b_idx, in_len:], skip_special_tokens=True).strip()
            decoded = decode_text(line, txt)
            out_rows.append(
                {
                    "drug_name": m_info[0],
                    "chembl_id": m_info[1],
                    "in_tahoe": m_info[2],
                    "tier": m_info[3],
                    "moa": m_info[4],
                    "cell_line": m_info[5],
                    "organ": m_info[6],
                    "dose": m_info[7],
                    "rep": m_info[8],
                    **decoded,
                }
            )
        done = min(start + batch_size, len(jobs))
        if done % (batch_size * 3) == 0 or done == len(jobs):
            print(f"  [Poised-shard{shard_idx}] {done}/{len(jobs)} generations complete")

    Path(f"/cache/poised_shard_{shard_idx}.json").write_text(json.dumps(out_rows))
    cache_vol.commit()
    print(f"[Poised-shard{shard_idx}] Finished {len(out_rows)} generations in {(time.time() - t0)/60:.2f} min.")
    return out_rows


@app.local_entrypoint()
def main(n_shards: int = 4, batch_size: int = 12, force_refresh: bool = False):
    import numpy as np
    import pandas as pd
    from scipy.stats import mannwhitneyu

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    lib_df = pd.read_csv(DATA_DIR / "poised_screen_drugs.csv")
    drug_records = lib_df[
        ["drug_name", "chembl_id", "canonical_smiles", "in_tahoe", "tier", "moa"]
    ].fillna("").to_dict(orient="records")

    print("Step 1/2: Preparing poised Tahoe-100M DMSO baselines (KATO III, Hs 766T, Panc 03.27, CFPAC-1, A549)...")
    base_info = prepare_poised_dmso_baselines.remote(force_refresh=force_refresh)
    base_df = pd.DataFrame(base_info["summary_rows"])
    base_df.to_csv(RESULTS_DIR / "poised_dmso_baselines_summary.csv", index=False)
    print(f"Saved -> {RESULTS_DIR / 'poised_dmso_baselines_summary.csv'}")
    print(base_df[["cell_line", "organ", "n_cells", "CLDN18", "cldn18_rank", "in_source_top1000", "FOXA2", "HNF1B", "GATA6", "JUN", "KLF5"]].to_string(index=False))

    print(f"\nStep 2/2: Launching poised CellGemma screen in parallel across {n_shards} x A100-40GB containers ({len(drug_records)} drugs x {len(base_info['lines'])} lines x 2 reps)...")
    chunks = [drug_records[i::n_shards] for i in range(n_shards)]
    all_rows = []
    for shard_rows in run_poised_shard.starmap([(i, c, "0.5 uM", 2, batch_size, 512) for i, c in enumerate(chunks)]):
        all_rows.extend(shard_rows)

    raw_df = pd.DataFrame(all_rows)
    raw_df.to_csv(RESULTS_DIR / "cellgemma_poised_raw_reps.csv", index=False)

    per_line = (
        raw_df.groupby(["drug_name", "chembl_id", "in_tahoe", "tier", "moa", "cell_line", "organ", "dose"], as_index=False)
        .agg(
            cldn18_lfc_mean=("cldn18_lfc", "mean"),
            cldn18_lfc_std=("cldn18_lfc", "std"),
            cldn18_up_rate=("cldn18_up_rank", lambda s: float(np.mean(s > 0))),
            cldn18_down_rate=("cldn18_down_rank", lambda s: float(np.mean(s > 0))),
            cldn18_best_up_rank=("cldn18_up_rank", lambda s: int(min([x for x in s if x > 0], default=-1))),
            ag_tf_count_mean=("ag_tf_up_count", "mean"),
            ag_tf_lfc_mean=("ag_tf_mean_lfc", "mean"),
            core_tf_count_mean=("core_tf_up_count", "mean"),
            core_tf_lfc_mean=("core_tf_mean_lfc", "mean"),
            ag_tfs_seen=("ag_tf_up_list", lambda s: ",".join(sorted({x for row in s if row for x in row.split(",")}))),
        )
    )
    per_line.to_csv(RESULTS_DIR / "cellgemma_poised_per_line.csv", index=False)

    piv = per_line.pivot_table(
        index=["drug_name", "chembl_id", "in_tahoe", "tier", "moa"],
        columns="cell_line",
        values="cldn18_lfc_mean",
        aggfunc="mean",
    ).reset_index()

    tumor_mask = per_line["organ"].isin(["Gastric", "Pancreas"])
    tumor_agg = (
        per_line[tumor_mask]
        .groupby("drug_name", as_index=False)
        .agg(
            tumor_cldn18_lfc=("cldn18_lfc_mean", "mean"),
            tumor_cldn18_max=("cldn18_lfc_mean", "max"),
            tumor_cldn18_up_rate=("cldn18_up_rate", "mean"),
            tumor_ag_tf_hits=("ag_tf_count_mean", "mean"),
            tumor_ag_tf_lfc=("ag_tf_lfc_mean", "mean"),
            tumor_core_tf_lfc=("core_tf_lfc_mean", "mean"),
        )
    )
    lung_agg = (
        per_line[per_line["organ"] == "Lung"]
        .groupby("drug_name", as_index=False)
        .agg(
            lung_cldn18_lfc=("cldn18_lfc_mean", "mean"),
            lung_cldn18_up_rate=("cldn18_up_rate", "mean"),
        )
    )

    summary = piv.merge(tumor_agg, on="drug_name").merge(lung_agg, on="drug_name", how="left")
    summary["lung_cldn18_lfc"] = summary["lung_cldn18_lfc"].fillna(0.0)
    summary["lung_cldn18_up_rate"] = summary["lung_cldn18_up_rate"].fillna(0.0)
    summary["poised_selectivity_score"] = (
        summary["tumor_cldn18_lfc"]
        + 0.5 * summary["tumor_cldn18_max"]
        + 0.5 * summary["tumor_core_tf_lfc"]
        - 1.2 * np.maximum(0.0, summary["lung_cldn18_lfc"])
    )
    summary = summary.sort_values("poised_selectivity_score", ascending=False).reset_index(drop=True)
    summary.to_csv(RESULTS_DIR / "cellgemma_poised_summary.csv", index=False)

    print(f"\nSaved all poised CellGemma results -> {RESULTS_DIR / 'cellgemma_poised_summary.csv'}")

    # Built-in Calibration Check: 12 wet-lab positives vs 8 wet-lab negatives
    pos = summary[summary["tier"] == "wetlab_positive_benchmark"]
    neg = summary[summary["tier"] == "wetlab_negative_control"]
    print("\n=== CELLGEMMA CALIBRATION: WET-LAB POSITIVES (n=12) vs NEGATIVES (n=8) ===")
    for col in [c for c in ["KATO III", "tumor_cldn18_lfc", "tumor_core_tf_lfc", "tumor_ag_tf_lfc", "poised_selectivity_score"] if c in summary.columns]:
        u_stat, p_val = mannwhitneyu(pos[col], neg[col], alternative="greater")
        auc = u_stat / (len(pos) * len(neg))
        print(f"  {col:26s} | pos_mean={pos[col].mean():+.5f} vs neg_mean={neg[col].mean():+.5f} | ROC-AUC={auc:.3f} | MWU p={p_val:.4g}")

    print("\n=== TOP 15 OVERALL (POISED CELLGEMMA SCREEN) ===")
    show_cols = [c for c in ["drug_name", "tier", "in_tahoe", "KATO III", "Hs 766T", "Panc 03.27", "CFPAC-1", "A549", "tumor_cldn18_up_rate", "tumor_core_tf_lfc", "poised_selectivity_score"] if c in summary.columns]
    print(summary[show_cols].head(15).to_string(index=False))

    print("\n=== ALL 10 HYPOTHESIS-DRIVEN FDA ANALOGS ===")
    print(summary[summary["tier"] == "unseen_fda_analog"][show_cols].to_string(index=False))
