#!/usr/bin/env python3
"""Shared helpers."""
def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.upper())
    if name: seqs[name] = "".join(buf)
    return seqs
