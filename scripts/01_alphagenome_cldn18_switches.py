"""Step 2.1: AlphaGenome multi-tissue regulatory map of the CLDN18 locus.

Compares Stomach (CLDN18.2 active), Lung (CLDN18.1 active), and Pancreas (silent
baseline) reference predictions across a 1 Mb window centered on CLDN18:
  - Exon 1b (CLDN18.2, ENST00000343735): chr3:137,998,735-137,999,088 (+)
  - Exon 1a (CLDN18.1, ENST00000183605): chr3:138,010,165-138,010,445 (+)
  - Shared Exons 2-5:                    chr3:138,023,658-138,033,649 (+)

Zero DNA mutations required — maps the native tissue-specific cis-regulatory
architecture (promoters, enhancers, chromatin accessibility, H3K27ac, CAGE, RNA-seq).
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import dotenv
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.models.v1 import dna_client

dotenv.load_dotenv(os.path.expanduser("~/.env"))

PROJECT_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = PROJECT_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# Verified GRCh38 coordinates (1-based closed -> converted to 0-based half-open where needed)
CLDN18_CENTER = 138_016_000
CLDN18_2_EXON1 = (137_998_735, 137_999_088)  # Target: Stomach / Tumor isoform
CLDN18_1_EXON1 = (138_010_165, 138_010_445)  # Off-target: Lung isoform
CLDN18_SHARED_EXONS = (138_023_658, 138_033_649)

CLDN18_2_PROM = (137_998_235, 137_999_088)
CLDN18_1_PROM = (138_009_665, 138_010_445)


def select_tissues(dna_model: dna_client.DnaClient) -> dict[str, list[str]]:
    """Inspect AlphaGenome track metadata to find stomach, lung, and pancreas ontologies."""
    meta = dna_model.output_metadata(organism=dna_client.Organism.HOMO_SAPIENS)

    records = []
    for attr in ["rna_seq", "cage", "dnase", "atac", "chip_histone"]:
        df = getattr(meta, attr, None)
        if df is None or df.empty:
            continue
        sub = df.copy()
        sub["modality"] = attr
        records.append(sub)
    all_meta = pd.concat(records, ignore_index=True)

    summary = {}
    for label, pat in [
        ("stomach", r"stomach|gastric|mucosa of stomach|ags|kato|mkn|nci-n87"),
        ("lung", r"^lung$|upper lobe of.*lung|lower lobe of.*lung|a549|alveol"),
        ("pancreas", r"pancrea|panc1|panc-1|aspc|cfpac|capan"),
    ]:
        m = all_meta["biosample_name"].astype(str).str.contains(pat, case=False, na=False)
        hits = (
            all_meta[m]
            .groupby(["ontology_curie", "biosample_name"])["modality"]
            .apply(lambda s: sorted(set(s)))
            .reset_index()
        )
        print(f"\n=== AlphaGenome ontologies matching '{label}' ({len(hits)}) ===")
        for _, r in hits.head(20).iterrows():
            print(f"  {r['ontology_curie']:18s} | {r['biosample_name']:42s} | {r['modality']}")
        summary[label] = hits.to_dict(orient="records")

    (RESULTS_DIR / "alphagenome_selected_ontologies.json").write_text(json.dumps(summary, indent=2))

    # Canonical primary organ UBERONs (stomach, lung, pancreas) plus key cell lines if present
    chosen: dict[str, list[str]] = {"stomach": [], "lung": [], "pancreas": []}
    for label, preferred in [
        ("stomach", ["UBERON:0000945", "UBERON:0001199", "UBERON:0001161"]),
        ("lung", ["UBERON:0002048", "UBERON:0008952", "EFO:0001086"]),
        ("pancreas", ["UBERON:0001264", "UBERON:0001150", "EFO:0002713"]),
    ]:
        avail = {r["ontology_curie"] for r in summary[label]}
        # Keep preferred first, plus any ontology with >= 3 modalities
        picks = [c for c in preferred if c in avail]
        for r in summary[label]:
            c = r["ontology_curie"]
            if c not in picks and len(r["modality"]) >= 3:
                picks.append(c)
        chosen[label] = picks[:4]
    print("\nChosen ontology CURIEs:", chosen)
    return chosen


def mean_over_region(tdata, start: int, end: int, mask=None) -> float:
    """Compute mean track signal over [start, end) using TrackData resolution."""
    if tdata is None or tdata.values.size == 0:
        return 0.0
    res = tdata.resolution
    i0 = max(0, (start - tdata.interval.start) // res)
    i1 = min(tdata.values.shape[0], (end - tdata.interval.start) // res)
    if i1 <= i0:
        return 0.0
    vals = tdata.values[i0:i1, :]
    if mask is not None:
        if not np.any(mask):
            return 0.0
        vals = vals[:, mask]
    return float(np.mean(vals))


def binned_profile(tdata, start: int, end: int, bin_size: int = 512, mask=None) -> tuple[np.ndarray, np.ndarray]:
    """Return exact aligned bin centers and mean signal across selected tracks."""
    res = tdata.resolution
    n_bins = (end - start) // bin_size
    edges = start + np.arange(n_bins + 1) * bin_size
    centers = 0.5 * (edges[:-1] + edges[1:])
    vals = tdata.values
    if mask is not None:
        vals = vals[:, mask]
    sig = np.mean(vals, axis=1) if vals.ndim == 2 else vals
    out_bins = np.zeros(n_bins, dtype=float)
    for idx in range(n_bins):
        i0 = max(0, int((edges[idx] - tdata.interval.start) // res))
        i1 = min(len(sig), max(i0 + 1, int((edges[idx + 1] - tdata.interval.start) // res)))
        if i1 > i0:
            out_bins[idx] = float(np.mean(sig[i0:i1]))
    return centers, out_bins


def main() -> None:
    dna_model = dna_client.create(
        api_key=os.environ["ALPHAGENOME_API_KEY"],
        address="dns:///gdmscience.googleapis.com:443",
    )

    chosen = select_tissues(dna_model)
    all_terms = sorted({t for lst in chosen.values() for t in lst})

    interval = genome.Interval("chr3", CLDN18_CENTER, CLDN18_CENTER + 1).resize(
        dna_client.SEQUENCE_LENGTH_1MB
    )
    print(f"\nPredicting 1 Mb interval {interval} for {len(all_terms)} ontologies...")
    out = dna_model.predict_interval(
        interval=interval,
        requested_outputs=[
            dna_client.OutputType.RNA_SEQ,
            dna_client.OutputType.CAGE,
            dna_client.OutputType.DNASE,
            dna_client.OutputType.ATAC,
            dna_client.OutputType.CHIP_HISTONE,
        ],
        ontology_terms=all_terms,
    )

    # 1. Quantify Isoform-Specific Activity (CLDN18.2 Exon 1 vs CLDN18.1 Exon 1 vs Shared Exons)
    isoform_rows = []
    for organ, curies in chosen.items():
        for mod_name, tdata, strand_filter, histone in [
            ("RNA_SEQ (+)", out.rna_seq, "+", None),
            ("CAGE (+)", out.cage, "+", None),
            ("DNASE", out.dnase, None, None),
            ("ATAC", out.atac, None, None),
            ("H3K27ac", out.chip_histone, None, "H3K27ac"),
            ("H3K4me3", out.chip_histone, None, "H3K4me3"),
        ]:
            if tdata is None or tdata.values.size == 0:
                continue
            md = tdata.metadata
            mask = md["ontology_curie"].isin(curies).to_numpy()
            if strand_filter and "strand" in md.columns:
                mask = mask & (md["strand"] == strand_filter).to_numpy()
            if histone and "histone_mark" in md.columns:
                mask = mask & (md["histone_mark"] == histone).to_numpy()
            n_tracks = int(np.sum(mask))
            if n_tracks == 0:
                continue
            isoform_rows.append(
                {
                    "organ": organ,
                    "modality": mod_name,
                    "n_tracks": n_tracks,
                    "cldn18_2_exon1": mean_over_region(tdata, *CLDN18_2_EXON1, mask),
                    "cldn18_1_exon1": mean_over_region(tdata, *CLDN18_1_EXON1, mask),
                    "cldn18_2_prom": mean_over_region(tdata, *CLDN18_2_PROM, mask),
                    "cldn18_1_prom": mean_over_region(tdata, *CLDN18_1_PROM, mask),
                    "shared_exons_2_5": mean_over_region(tdata, *CLDN18_SHARED_EXONS, mask),
                }
            )

    iso_df = pd.DataFrame(isoform_rows)
    iso_df.to_csv(RESULTS_DIR / "cldn18_isoform_activity.csv", index=False)
    print("\n=== Quantitative Isoform & Promoter Signal (AlphaGenome Reference Predictions) ===")
    print(iso_df.to_string(index=False))

    # 2. Discover Stomach-Specific vs Lung-Specific Cis-Regulatory Elements (+/- 150 kb around CLDN18)
    scan_start, scan_end = 137_850_000, 138_180_000
    bin_size = 500

    def organ_mask(tdata, organ: str, histone: str | None = None, strand: str | None = None):
        md = tdata.metadata
        m = md["ontology_curie"].isin(chosen[organ]).to_numpy()
        if histone and "histone_mark" in md.columns:
            m = m & (md["histone_mark"] == histone).to_numpy()
        if strand and "strand" in md.columns:
            m = m & (md["strand"] == strand).to_numpy()
        return m

    centers, st_dnase = binned_profile(out.dnase, scan_start, scan_end, bin_size, organ_mask(out.dnase, "stomach"))
    _, lu_dnase = binned_profile(out.dnase, scan_start, scan_end, bin_size, organ_mask(out.dnase, "lung"))
    _, pa_dnase = binned_profile(out.dnase, scan_start, scan_end, bin_size, organ_mask(out.dnase, "pancreas"))

    _, st_h3k27 = binned_profile(out.chip_histone, scan_start, scan_end, bin_size, organ_mask(out.chip_histone, "stomach", "H3K27ac"))
    _, lu_h3k27 = binned_profile(out.chip_histone, scan_start, scan_end, bin_size, organ_mask(out.chip_histone, "lung", "H3K27ac"))
    _, pa_h3k27 = binned_profile(out.chip_histone, scan_start, scan_end, bin_size, organ_mask(out.chip_histone, "pancreas", "H3K27ac"))

    peak_df = pd.DataFrame(
        {
            "bin_start": (centers - bin_size / 2).astype(int),
            "bin_end": (centers + bin_size / 2).astype(int),
            "dist_to_18_2_tss_kb": np.round((centers - CLDN18_2_EXON1[0]) / 1000.0, 2),
            "stomach_dnase": st_dnase,
            "lung_dnase": lu_dnase,
            "pancreas_dnase": pa_dnase,
            "stomach_h3k27ac": st_h3k27,
            "lung_h3k27ac": lu_h3k27,
            "pancreas_h3k27ac": pa_h3k27,
        }
    )
    peak_df["stomach_vs_lung_dnase_ratio"] = (peak_df["stomach_dnase"] + 0.05) / (peak_df["lung_dnase"] + 0.05)
    peak_df["stomach_vs_lung_h3k27_ratio"] = (peak_df["stomach_h3k27ac"] + 0.5) / (peak_df["lung_h3k27ac"] + 0.5)
    peak_df["stomach_specificity_score"] = (
        (peak_df["stomach_dnase"] - peak_df["lung_dnase"]) * np.maximum(peak_df["stomach_h3k27ac"], 0.1)
    )
    peak_df["lung_specificity_score"] = (
        (peak_df["lung_dnase"] - peak_df["stomach_dnase"]) * np.maximum(peak_df["lung_h3k27ac"], 0.1)
    )
    peak_df.to_csv(RESULTS_DIR / "cldn18_enhancer_bins_500bp.csv", index=False)

    print("\n=== Top 15 STOMACH-SPECIFIC Regulatory Bins (CLDN18.2 Candidate Switches) ===")
    print(
        peak_df.sort_values("stomach_specificity_score", ascending=False)
        .head(15)[
            ["bin_start", "bin_end", "dist_to_18_2_tss_kb", "stomach_dnase", "lung_dnase", "pancreas_dnase", "stomach_h3k27ac", "lung_h3k27ac"]
        ]
        .to_string(index=False)
    )

    print("\n=== Top 10 LUNG-SPECIFIC Regulatory Bins (CLDN18.1 Off-Target Switches) ===")
    print(
        peak_df.sort_values("lung_specificity_score", ascending=False)
        .head(10)[
            ["bin_start", "bin_end", "dist_to_18_2_tss_kb", "stomach_dnase", "lung_dnase", "pancreas_dnase", "stomach_h3k27ac", "lung_h3k27ac"]
        ]
        .to_string(index=False)
    )

    # 3. Publication-quality visual figure of the CLDN18 locus (137,940,000 - 138,050,000)
    plot_start, plot_end = 137_940_000, 138_050_000
    fig, axes = plt.subplots(4, 1, figsize=(13, 10), sharex=True)
    colors = {"stomach": "#d62728", "lung": "#1f77b4", "pancreas": "#2ca02c"}

    panels = [
        ("RNA-seq (+ strand)", out.rna_seq, "+", None, 200),
        ("CAGE TSS (+ strand)", out.cage, "+", None, 200),
        ("Chromatin Accessibility (DNASE)", out.dnase, None, None, 200),
        ("Active Enhancer Mark (H3K27ac)", out.chip_histone, None, "H3K27ac", 500),
    ]
    for ax, (title, tdata, strand, hist, bsz) in zip(axes, panels):
        for organ in ["stomach", "lung", "pancreas"]:
            m = organ_mask(tdata, organ, hist, strand)
            if np.any(m):
                x, y = binned_profile(tdata, plot_start, plot_end, bsz, m)
                ax.plot(x / 1e6, y, label=organ.capitalize(), color=colors[organ], lw=1.6, alpha=0.9)
        ax.axvspan(CLDN18_2_EXON1[0] / 1e6, CLDN18_2_EXON1[1] / 1e6, color="#d62728", alpha=0.22, label="CLDN18.2 Exon 1b" if ax is axes[0] else None)
        ax.axvspan(CLDN18_1_EXON1[0] / 1e6, CLDN18_1_EXON1[1] / 1e6, color="#1f77b4", alpha=0.22, label="CLDN18.1 Exon 1a" if ax is axes[0] else None)
        ax.axvspan(CLDN18_SHARED_EXONS[0] / 1e6, CLDN18_SHARED_EXONS[1] / 1e6, color="gray", alpha=0.12, label="Shared Exons 2-5" if ax is axes[0] else None)
        ax.set_ylabel(title, fontsize=10, fontweight="bold")
        ax.grid(alpha=0.25)
        if ax is axes[0]:
            ax.legend(loc="upper right", ncol=3, fontsize=9)

    axes[-1].set_xlabel("Chromosome 3 Position (Mb, GRCh38)", fontsize=11, fontweight="bold")
    fig.suptitle(
        "AlphaGenome Reference Regulatory Map of CLDN18: Stomach (CLDN18.2) vs Lung (CLDN18.1) vs Pancreas",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig_path = RESULTS_DIR / "fig1_cldn18_stomach_vs_lung_tracks.png"
    plt.savefig(fig_path, dpi=180)
    plt.close()
    print(f"\nSaved figure -> {fig_path}")


if __name__ == "__main__":
    main()
