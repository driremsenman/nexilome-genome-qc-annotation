#!/usr/bin/env python3
"""
Validate predicted genes against the reference annotation (gene-level, same strand).
Sensitivity = % of reference genes recovered by a prediction.
Precision   = % of predictions that overlap a reference gene.
-> updates results/annotation.json
"""
import json
import numpy as np

def load_reference(gff3):
    ref = {}
    for line in open(gff3):
        if line.startswith("#"): continue
        f = line.rstrip().split("\t")
        if len(f) > 2 and f[2] == "gene" and "protein_coding" in f[8]:
            ref.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6]))
    return ref

def overlaps(a, blist):
    s, e, st = a
    for bs, be, bst in blist:
        if bst == st and not (e < bs or s > be):
            return True
    return False

def main():
    pred = json.load(open("results/_predicted.json"))["_genes_by_seq"]
    pred = {k: [tuple(x) for x in v] for k, v in pred.items()}
    ref = load_reference("data/ref.gff3")

    n_ref = sum(len(v) for v in ref.values())
    hit = sum(1 for ch, lst in ref.items() for g in lst if overlaps(g, pred.get(ch, [])))
    tp = sum(len(v) for v in pred.values())
    ph = sum(1 for ch, lst in pred.items() for g in lst if overlaps(g, ref.get(ch, [])))

    summary = json.load(open("results/_predicted.json"))["annotation"]
    summary.update({
        "reference_genes": n_ref,
        "sensitivity_pct": round(100 * hit / n_ref, 1),
        "precision_pct": round(100 * ph / tp, 1),
    })
    json.dump(summary, open("results/annotation.json", "w"), indent=2)
    print("[VALIDATION]", summary)

if __name__ == "__main__":
    main()
