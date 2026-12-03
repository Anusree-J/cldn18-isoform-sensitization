"""Step 4: Parallelized Serverless NVIDIA A100 CellGemma (google/cellgemma-e4b) Virtual Drug Screen on Modal.

Upgraded architecture:
  - Uses already-cached Tahoe-100M DMSO baselines & CellGemma weights in Modal Volume `cellgemma-cldn18-cache`.
  - Runs Stage 1 (all 172 FDA drugs x 3 core lines) in parallel across 4 A100-40GB shards (~8 min wall clock),
    immediately saving `cellgemma_stage1_screen.csv` locally before Stage 2 starts.
  - Runs Stage 2 (top 16 hits: 10 novel unseen FDA + 6 Tahoe calibration x 5 lines x 2 doses x 2 reps)
    in parallel across 4 A100-40GB shards (~7 min wall clock), saving all final CSVs locally.

Usage:
  uv run modal run scripts/04_modal_cellgemma_screen.py
"""

from __future__ import annotations

import json
from pathlib import Path
import modal

PROJECT_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"

app = modal.App("cldn18-cellgemma-discovery")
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

TARGET_LINES = {
    "CVCL_0480": ("PANC-1", "Pancreas"),
    "CVCL_0428": ("MIA PaCa-2", "Pancreas"),
    "CVCL_0186": ("BxPC-3", "Pancreas"),
    "CVCL_0152": ("AsPC-1", "Pancreas"),
    "CVCL_0139": ("AGS", "Gastric"),
    "CVCL_0099": ("SNU-1", "Gastric"),
    "CVCL_1603": ("NCI-N87", "Gastric"),
    "CVCL_0023": ("A549", "Lung"),
    "CVCL_1559": ("NCI-H358", "Lung"),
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
    timeout=900,
    volumes={"/cache": cache_vol},
)
def prepare_tahoe_dmso_baselines(force_refresh: bool = False) -> dict:
    """Load cached Tahoe-100M DMSO baselines (or extract if missing)."""
    import numpy as np
    import pandas as pd
    import pyarrow.parquet as pq
    from huggingface_hub import hf_hub_download

    cache_path = Path("/cache/tahoe_dmso_baselines_v1.json")
    if cache_path.exists() and not force_refresh:
        payload = json.loads(cache_path.read_text())
        print(f"Loaded cached Tahoe-100M DMSO baselines ({len(payload['baselines'])} lines) from Modal Volume.")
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

    min_cells, max_cells = 60, 120
    accum = {cid: np.zeros(n_genes, dtype=np.float64) for cid in TARGET_LINES}
    counts = {cid: 0 for cid in TARGET_LINES}
    candidate_shards = list(range(220, 270)) + list(range(190, 220)) + list(range(0, 190, 5)) + list(range(450, 520))
    scanned = 0
    for sh in candidate_shards:
        fname = f"data/train-{sh:05d}-of-03388.parquet"
        try:
            local_p = hf_hub_download("tahoebio/Tahoe-100M", fname, repo_type="dataset")
            drugs_col = pq.read_table(local_p, columns=["drug"]).column("drug").to_pylist()
        except Exception:
            continue
        if "DMSO_TF" not in set(drugs_col):
            continue
        df_sh = pq.read_table(local_p, columns=["drug", "cell_line_id", "genes", "expressions"]).to_pandas()
        df_dmso = df_sh[(df_sh["drug"] == "DMSO_TF") & (df_sh["cell_line_id"].isin(TARGET_LINES))]
        for row in df_dmso.itertuples(index=False):
            scanned += 1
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
        if all(c >= min_cells for c in counts.values()):
            break

    mean_vec = np.array([mean_deltas[g] for g in tahoe_genes], dtype=np.float32)
    key_markers = ["CLDN18", "FOXA1", "FOXA2", "GATA4", "GATA6", "HNF1A", "HNF4A", "FOS", "JUN", "KLF5", "NKX2-1"]
    baselines, summary_rows = {}, []
    for cid, (name, organ) in TARGET_LINES.items():
        if counts[cid] == 0:
            continue
        raw = accum[cid]
        s = raw.sum()
        ctrl_expr = np.log1p(raw / s * TARGET_SUM).astype(np.float32) if s > 0 else np.zeros(n_genes, dtype=np.float32)
        base_vec = np.maximum(0.0, ctrl_expr + mean_vec).astype(np.float32)
        baselines[name] = {
            "cell_line_id": cid, "organ": organ, "n_dmso_cells": int(counts[cid]),
            "ctrl_expr": ctrl_expr.tolist(), "baseline": base_vec.tolist(),
        }
        rec = {"cell_line": name, "organ": organ, "n_cells": int(counts[cid])}
        for mk in key_markers:
            rec[mk] = round(float(ctrl_expr[gene_to_idx[mk]]), 4)
        summary_rows.append(rec)

    payload = {"genes": tahoe_genes, "baselines": baselines, "summary_rows": summary_rows, "scanned": scanned}
    cache_path.write_text(json.dumps(payload))
    cache_vol.commit()
    return {"summary_rows": summary_rows, "lines": list(baselines.keys())}


def _load_model_and_baselines():
    """Helper run inside GPU containers to load cached CellGemma, Tahoe decoder, and DMSO baselines."""
    import time
    import numpy as np
    import safetensors.torch
    import torch
    from torch import nn
    from huggingface_hub import hf_hub_download
    from transformers import AutoModelForCausalLM, AutoTokenizer

    cache_vol.reload()
    base_payload = json.loads(Path("/cache/tahoe_dmso_baselines_v1.json").read_text())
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


def _run_jobs(model, tokenizer, decoder, gene_to_idx, baselines, jobs, batch_size: int, max_new_tokens: int, shard_label: str):
    import numpy as np
    import torch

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
        tf_up = [tf for tf in AG_CLDN18_2_TFS if tf in up]
        tf_lfcs = [float(pred_lfc[gene_to_idx[tf]]) for tf in AG_CLDN18_2_TFS]
        return {
            "cldn18_lfc": float(pred_lfc[c_idx]),
            "cldn18_pred": float(pred_expr[c_idx]),
            "cldn18_up_rank": int(up.index("CLDN18") + 1) if "CLDN18" in up else -1,
            "cldn18_down_rank": int(down.index("CLDN18") + 1) if "CLDN18" in down else -1,
            "n_up": len(up),
            "n_down": len(down),
            "ag_tf_up_count": len(tf_up),
            "ag_tf_up_list": ",".join(tf_up),
            "ag_tf_mean_lfc": float(np.mean(tf_lfcs)),
            "top10_up": ",".join(up[:10]),
        }

    out = []
    for start in range(0, len(jobs), batch_size):
        chunk = jobs[start : start + batch_size]
        prompts = [format_prompt(*j) for j in chunk]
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
        for b_idx, (line, _, _, _) in enumerate(chunk):
            txt = tokenizer.decode(gen[b_idx, in_len:], skip_special_tokens=True).strip()
            out.append(decode_text(line, txt))
        done = min(start + batch_size, len(jobs))
        if done % (batch_size * 4) == 0 or done == len(jobs):
            print(f"  [{shard_label}] {done}/{len(jobs)} generations complete")
    return out


@app.function(
    image=image,
    gpu="A100-40GB",
    memory=32768,
    timeout=3600,
    volumes={"/cache": cache_vol},
)
def run_stage1_shard(shard_idx: int, drug_records: list[dict], batch_size: int = 12) -> list[dict]:
    """Run one parallel Stage 1 shard (approx 43 drugs x 3 lines = 129 gens -> ~6-8 min)."""
    import time
    t0 = time.time()
    model, tokenizer, decoder, _, gene_to_idx, baselines = _load_model_and_baselines()

    def pick(pref):
        for p in pref:
            if p in baselines:
                return p
        return list(baselines.keys())[0]

    stage1_lines = [
        ("panc", pick(["PANC-1", "MIA PaCa-2", "AsPC-1"])),
        ("gast", pick(["SNU-1", "AGS", "NCI-N87"])),
        ("lung", pick(["A549", "NCI-H358"])),
    ]
    jobs = [(line, rec["drug_name"], rec["canonical_smiles"], "1.0 uM") for rec in drug_records for _, line in stage1_lines]
    outs = _run_jobs(model, tokenizer, decoder, gene_to_idx, baselines, jobs, batch_size=batch_size, max_new_tokens=320, shard_label=f"S1-shard{shard_idx}")

    rows = []
    for i, rec in enumerate(drug_records):
        row = {
            "drug_name": rec["drug_name"],
            "chembl_id": rec.get("chembl_id", ""),
            "in_tahoe": bool(rec["in_tahoe"]),
            "moa": rec.get("moa", ""),
            "source": rec.get("source", ""),
            "canonical_smiles": rec["canonical_smiles"],
        }
        for j, (tag, _) in enumerate(stage1_lines):
            for k, v in outs[i * 3 + j].items():
                row[f"{tag}_{k}"] = v
        tumor_mean = 0.5 * (row["panc_cldn18_lfc"] + row["gast_cldn18_lfc"])
        tumor_max = max(row["panc_cldn18_lfc"], row["gast_cldn18_lfc"])
        lung_pen = max(0.0, row["lung_cldn18_lfc"])
        tf_bonus = 0.5 * (row["panc_ag_tf_mean_lfc"] + row["gast_ag_tf_mean_lfc"])
        row["tumor_mean_cldn18_lfc"] = tumor_mean
        row["tumor_max_cldn18_lfc"] = tumor_max
        row["tumor_vs_lung_selectivity"] = tumor_mean - lung_pen
        row["composite_score"] = tumor_max + 0.5 * tumor_mean + 0.35 * tf_bonus - 1.2 * lung_pen
        rows.append(row)

    Path(f"/cache/stage1_shard_{shard_idx}.json").write_text(json.dumps(rows))
    cache_vol.commit()
    print(f"[S1-shard{shard_idx}] Finished {len(rows)} drugs in {(time.time() - t0)/60:.2f} min.")
    return rows


@app.function(
    image=image,
    gpu="A100-40GB",
    memory=32768,
    timeout=3600,
    volumes={"/cache": cache_vol},
)
def run_stage2_shard(shard_idx: int, drug_records: list[dict], batch_size: int = 12) -> list[dict]:
    """Run one parallel Stage 2 deep-validation shard (4 drugs x 5 lines x 2 doses x 2 reps = 80 gens -> ~5-7 min)."""
    import time
    t0 = time.time()
    model, tokenizer, decoder, _, gene_to_idx, baselines = _load_model_and_baselines()

    deep_lines = [l for l in ["PANC-1", "MIA PaCa-2", "AsPC-1", "SNU-1", "A549", "BxPC-3", "AGS", "NCI-H358"] if l in baselines]
    doses = ["0.5 uM", "5.0 uM"]
    n_reps = 2

    meta, jobs = [], []
    for drow in drug_records:
        for line in deep_lines:
            for dose in doses:
                for rep in range(n_reps):
                    meta.append((drow["drug_name"], drow.get("chembl_id", ""), bool(drow["in_tahoe"]), drow.get("moa", ""), line, baselines[line]["organ"], dose, rep))
                    jobs.append((line, drow["drug_name"], drow["canonical_smiles"], dose))

    outs = _run_jobs(model, tokenizer, decoder, gene_to_idx, baselines, jobs, batch_size=batch_size, max_new_tokens=640, shard_label=f"S2-shard{shard_idx}")
    rows = []
    for (dname, cid, in_t, moa, line, organ, dose, rep), m in zip(meta, outs):
        rows.append({
            "drug_name": dname, "chembl_id": cid, "in_tahoe": in_t, "moa": moa,
            "cell_line": line, "organ": organ, "dose": dose, "rep": rep, **m,
        })
    Path(f"/cache/stage2_shard_{shard_idx}.json").write_text(json.dumps(rows))
    cache_vol.commit()
    print(f"[S2-shard{shard_idx}] Finished {len(rows)} deep reps in {(time.time() - t0)/60:.2f} min.")
    return rows


@app.local_entrypoint()
def main(n_shards: int = 4, batch_size: int = 12):
    import numpy as np
    import pandas as pd

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    lib_df = pd.read_csv(DATA_DIR / "fda_drug_library.csv")
    drug_records = lib_df[
        ["drug_name", "chembl_id", "canonical_smiles", "in_tahoe", "moa", "source"]
    ].fillna("").to_dict(orient="records")

    print("Step 1/3: Loading cached Tahoe-100M DMSO baselines...")
    base_info = prepare_tahoe_dmso_baselines.remote()
    pd.DataFrame(base_info["summary_rows"]).to_csv(RESULTS_DIR / "tahoe_dmso_baselines_summary.csv", index=False)
    print(f"Saved -> {RESULTS_DIR / 'tahoe_dmso_baselines_summary.csv'}")

    print(f"\nStep 2/3: Launching Stage 1 in parallel across {n_shards} x A100-40GB containers ({len(drug_records)} drugs)...")
    chunks = [drug_records[i::n_shards] for i in range(n_shards)]
    s1_all = []
    for shard_rows in run_stage1_shard.starmap([(i, c, batch_size) for i, c in enumerate(chunks)]):
        s1_all.extend(shard_rows)

    s1_df = pd.DataFrame(s1_all).sort_values("composite_score", ascending=False).reset_index(drop=True)
    s1_path = RESULTS_DIR / "cellgemma_stage1_screen.csv"
    s1_df.to_csv(s1_path, index=False)
    print(f"\nSaved Stage 1 IMMEDIATELY -> {s1_path}")
    print("Stage 1 Top 15 overall:")
    print(s1_df[["drug_name", "in_tahoe", "moa", "panc_cldn18_lfc", "gast_cldn18_lfc", "lung_cldn18_lfc", "composite_score"]].head(15).to_string(index=False))

    # Select top 16 for Stage 2 deep validation (10 novel unseen FDA + 6 Tahoe calibration)
    top_unseen = s1_df[~s1_df["in_tahoe"]].head(10)
    top_cal = s1_df[s1_df["in_tahoe"]].head(6)
    s2_drugs = pd.concat([top_unseen, top_cal], ignore_index=True).drop_duplicates(subset=["drug_name"]).to_dict(orient="records")

    print(f"\nStep 3/3: Launching Stage 2 deep validation in parallel across {n_shards} x A100-40GB containers ({len(s2_drugs)} top hits)...")
    s2_chunks = [s2_drugs[i::n_shards] for i in range(n_shards)]
    s2_all = []
    for shard_rows in run_stage2_shard.starmap([(i, c, batch_size) for i, c in enumerate(s2_chunks)]):
        s2_all.extend(shard_rows)

    s2_raw_df = pd.DataFrame(s2_all)
    s2_raw_df.to_csv(RESULTS_DIR / "cellgemma_stage2_raw_reps.csv", index=False)

    agg_s2 = (
        s2_raw_df.groupby(["drug_name", "chembl_id", "in_tahoe", "moa", "cell_line", "organ", "dose"], as_index=False)
        .agg(
            cldn18_lfc_mean=("cldn18_lfc", "mean"),
            cldn18_lfc_std=("cldn18_lfc", "std"),
            cldn18_hit_rate=("cldn18_up_rank", lambda s: float(np.mean(s > 0))),
            cldn18_best_rank=("cldn18_up_rank", lambda s: int(min([x for x in s if x > 0], default=-1))),
            ag_tf_count_mean=("ag_tf_up_count", "mean"),
            ag_tf_lfc_mean=("ag_tf_mean_lfc", "mean"),
            ag_tfs_seen=("ag_tf_up_list", lambda s: ",".join(sorted({x for row in s if row for x in row.split(",")}))),
        )
    )
    agg_s2.to_csv(RESULTS_DIR / "cellgemma_stage2_deep_hits.csv", index=False)

    piv = agg_s2.pivot_table(index=["drug_name", "chembl_id", "in_tahoe", "moa"], columns="organ", values="cldn18_lfc_mean", aggfunc="mean").reset_index()
    hit_piv = agg_s2[agg_s2["organ"].isin(["Pancreas", "Gastric"])].groupby("drug_name")["cldn18_hit_rate"].mean().rename("tumor_hit_rate")
    tf_piv = agg_s2[agg_s2["organ"].isin(["Pancreas", "Gastric"])].groupby("drug_name")["ag_tf_count_mean"].mean().rename("tumor_ag_tf_hits")
    tf_lfc_piv = agg_s2[agg_s2["organ"].isin(["Pancreas", "Gastric"])].groupby("drug_name")["ag_tf_lfc_mean"].mean().rename("tumor_ag_tf_lfc")
    summary = piv.merge(hit_piv, on="drug_name").merge(tf_piv, on="drug_name").merge(tf_lfc_piv, on="drug_name")
    for col in ["Pancreas", "Gastric", "Lung"]:
        if col not in summary.columns:
            summary[col] = 0.0
    summary["selectivity_index"] = 0.5 * (summary["Pancreas"] + summary["Gastric"]) - np.maximum(0.0, summary["Lung"])
    summary = summary.sort_values("selectivity_index", ascending=False)
    summary.to_csv(RESULTS_DIR / "cellgemma_final_summary.csv", index=False)

    print("\n=== FINAL MULTI-LINE VALIDATED CELLGEMMA SUMMARY ===")
    print(summary.to_string(index=False))
