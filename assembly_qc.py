#!/usr/bin/env python3
"""Assembly contiguity + composition QC. -> results/qc.json, results/gc_windows.npy"""
import os, json
import numpy as np
from common import read_fasta

def nx(lengths, total, frac):
    cum = 0
    for i, l in enumerate(lengths, 1):
        cum += l
        if cum >= total * frac:
            return l, i
    return lengths[-1], len(lengths)

def main():
    os.makedirs("results", exist_ok=True)
    seqs = read_fasta("data/genome.fa")
    lengths = sorted((len(v) for v in seqs.values()), reverse=True)
    total = sum(lengths)
    n50, l50 = nx(lengths, total, 0.5)
    gc = sum(v.count("G") + v.count("C") for v in seqs.values())
    ns = sum(v.count("N") for v in seqs.values())
    qc = {
        "n_sequences": len(seqs), "total_bp": total, "longest_bp": lengths[0],
        "N50": n50, "L50": l50, "gc_percent": round(100 * gc / total, 2), "N_bases": ns,
        "sequence_lengths": {k: len(v) for k, v in seqs.items()},
    }
    json.dump(qc, open("results/qc.json", "w"), indent=2)
    # GC across 10 kb windows on the largest sequence
    chrom = max(seqs.values(), key=len); win = 10000
    gcw = [100 * (chrom[i:i+win].count("G") + chrom[i:i+win].count("C")) / win
           for i in range(0, len(chrom) - win, win)]
    np.save("results/gc_windows.npy", np.array(gcw))
    print("[QC]", qc)

if __name__ == "__main__":
    main()
