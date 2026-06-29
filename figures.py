#!/usr/bin/env python3
"""Branded figure: karyotype (chromosome lengths) + GC distribution + gene lengths."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import gridspec
from common import read_fasta

BG, PANEL, WHITE, DIM = "#0c0922", "#140f33", "#f2f0ff", "#bdb6e3"
CYA, PUR, AMB, BLU = "#22d3ee", "#8b5cf6", "#f59e0b", "#5b8def"

def main():
    os.makedirs("figures", exist_ok=True)
    qc = json.load(open("results/qc.json"))
    ann = json.load(open("results/annotation.json"))
    gcw = np.load("results/gc_windows.npy")
    gl = np.load("results/gene_lengths.npy")
    lens = qc["sequence_lengths"]
    nuc = sorted([(k, v) for k, v in lens.items() if k.lower() != "mito"], key=lambda x: -x[1])

    fig = plt.figure(figsize=(9.4, 6.6), dpi=200); fig.patch.set_facecolor(BG)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.15, 3.0], hspace=0.55, wspace=0.22, figure=fig)

    t = fig.add_subplot(gs[0, :]); t.set_facecolor(BG)
    t.bar(range(len(nuc)), [v/1e6 for _, v in nuc], color=BLU, edgecolor=BG, width=0.78)
    t.axhline(qc["N50"]/1e6, color=AMB, lw=1.6, ls="--")
    t.set_xticks(range(len(nuc))); t.set_xticklabels([k for k, _ in nuc], color=DIM, fontsize=8.5)
    t.set_ylabel("Mb", color=DIM); t.tick_params(colors=DIM, labelsize=8.5)
    for s in t.spines.values(): s.set_color("#2c2566")
    t.set_title(f"Assembly  ·  {len(nuc)} chromosomes  ·  {qc['total_bp']/1e6:.2f} Mb  ·  "
                f"N50 {qc['N50']/1e3:.0f} kb  ·  {qc['N_bases']} gaps", color=WHITE, fontsize=11.5, pad=6)

    a = fig.add_subplot(gs[1, 0]); b = fig.add_subplot(gs[1, 1])
    for ax in (a, b):
        ax.set_facecolor(PANEL)
        for s in ax.spines.values(): s.set_color("#2c2566")
        ax.tick_params(colors=DIM, labelsize=9); ax.grid(True, color="#241c52", lw=0.6, alpha=0.6)
    a.hist(gcw, bins=40, color=CYA, alpha=0.9, edgecolor=BG, linewidth=0.4)
    a.axvline(qc["gc_percent"], color=AMB, lw=2, ls="--")
    a.set_title("GC content (10 kb windows)", color=WHITE, fontsize=11, pad=8)
    a.set_xlabel("GC %", color=DIM); a.set_ylabel("windows", color=DIM)
    b.hist(np.clip(gl, 0, 4000), bins=45, color=PUR, alpha=0.9, edgecolor=BG, linewidth=0.4)
    b.axvline(ann["mean_gene_bp"], color=AMB, lw=2, ls="--")
    b.set_title(f"Predicted genes  ({ann['predicted_genes']:,})", color=WHITE, fontsize=11, pad=8)
    b.set_xlabel("gene length (bp, capped 4 kb)", color=DIM); b.set_ylabel("genes", color=DIM)
    fig.savefig("figures/genome_overview.png", facecolor=BG, bbox_inches="tight"); plt.close(fig)
    print("figure -> figures/genome_overview.png")

if __name__ == "__main__":
    main()
