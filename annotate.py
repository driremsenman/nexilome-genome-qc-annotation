#!/usr/bin/env python3
"""
Intron-aware structural annotation with AUGUSTUS (eukaryotic gene prediction).

Splits the genome by sequence, runs AUGUSTUS per sequence (resumable), combines
predictions. Requires AUGUSTUS installed as a system tool:
    apt-get install augustus augustus-data      (or conda install -c bioconda augustus)

-> results/genome.gff3, results/gene_lengths.npy, results/annotation.json
"""
import os, sys, json, subprocess
import numpy as np
from common import read_fasta

SPECIES = "saccharomyces_cerevisiae_S288C"   # AUGUSTUS pre-trained model
CONFIG_PATH = os.environ.get("AUGUSTUS_CONFIG_PATH", "/usr/share/augustus/config")

def split_genome(seqs, outdir="work"):
    os.makedirs(outdir, exist_ok=True)
    for name, seq in seqs.items():
        p = f"{outdir}/{name}.fa"
        if os.path.exists(p): continue
        with open(p, "w") as f:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i+80] + "\n")

def run_augustus(names, outdir="work"):
    env = dict(os.environ, AUGUSTUS_CONFIG_PATH=CONFIG_PATH)
    for name in names:
        out = f"{outdir}/{name}.gff3"
        if os.path.exists(out) and os.path.getsize(out) > 0:
            continue
        tmp = f"{outdir}/{name}.tmp"
        r = subprocess.run(["augustus", f"--species={SPECIES}", "--gff3=on",
                            f"{outdir}/{name}.fa"],
                           stdout=open(tmp, "w"), stderr=subprocess.DEVNULL, env=env)
        if r.returncode == 0:
            os.rename(tmp, out)
            print(f"  annotated {name}")

def combine(names, outdir="work"):
    genes, introns, glens = {}, 0, []
    with open("results/genome.gff3", "w") as comb:
        for name in names:
            for line in open(f"{outdir}/{name}.gff3"):
                comb.write(line)
                if line.startswith("#") or "\t" not in line: continue
                f = line.rstrip().split("\t")
                if f[2] == "gene":
                    genes.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6]))
                    glens.append(int(f[4]) - int(f[3]) + 1)
                elif f[2] == "intron":
                    introns += 1
    return genes, introns, glens

def main():
    os.makedirs("results", exist_ok=True)
    seqs = read_fasta("data/genome.fa")
    names = list(seqs.keys())
    split_genome(seqs)
    run_augustus(names)
    genes, introns, glens = combine(names)
    n = sum(len(v) for v in genes.values())
    summary = {"predicted_genes": n, "introns": introns,
               "mean_gene_bp": int(np.mean(glens)), "median_gene_bp": int(np.median(glens))}
    json.dump({"annotation": summary, "_genes_by_seq": genes},
              open("results/_predicted.json", "w"))
    np.save("results/gene_lengths.npy", np.array(glens))
    print("[ANNOTATION]", summary)

if __name__ == "__main__":
    main()
