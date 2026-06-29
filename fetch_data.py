#!/usr/bin/env python3
"""Download a public eukaryotic genome + reference annotation (S. cerevisiae R64-1-1)."""
import os, urllib.request, gzip, shutil
BASE = ("https://raw.githubusercontent.com/Shiva-akhlaghi/"
        "Ensembl-Saccharomyces-cerevisiae-S288C/main")
FILES = {
    "data/genome.fa.gz":  f"{BASE}/genome/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz",
    "data/ref.gff3.gz":   f"{BASE}/annotations/Saccharomyces_cerevisiae.R64-1-1.62.gff3.gz",
}
def main():
    os.makedirs("data", exist_ok=True)
    for dst, url in FILES.items():
        print("downloading", url)
        urllib.request.urlretrieve(url, dst)
        with gzip.open(dst, "rb") as f, open(dst[:-3], "wb") as o:
            shutil.copyfileobj(f, o)
    print("saved -> data/genome.fa, data/ref.gff3")
if __name__ == "__main__":
    main()
