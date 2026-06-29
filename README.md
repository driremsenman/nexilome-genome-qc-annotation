# Nexilome — genome assembly QC + eukaryotic annotation pipeline

> **PRIVATE / PROPRIETARY.** © Nexilome — see `LICENSE`. Host this repository as **Private**.
> Public datasets are downloaded at run time and remain under their own licences.

Assembly contiguity/composition QC + **intron-aware** structural annotation
(AUGUSTUS), **validated** against a reference annotation (gene-level
sensitivity/precision).

## Result (public *S. cerevisiae* R64-1-1)
- Assembly: 16 chromosomes (+ mito), 12.16 Mb, N50 924 kb, GC 38.2%, 0 gaps
- Annotation: 5,465 genes, 426 introns, mean gene 1,595 bp
- **Validation vs Ensembl reference: 84.1% of genes recovered, 98.7% precision**

![overview](figures/genome_overview.png)

## Dependencies
- Python: `numpy`, `matplotlib` (`pip install -r requirements.txt`)
- **AUGUSTUS** (system tool, not pip):
  `apt-get install augustus augustus-data`  or  `conda install -c bioconda augustus`
  Set `AUGUSTUS_CONFIG_PATH` if not at `/usr/share/augustus/config`.

## Run
```bash
export AUGUSTUS_CONFIG_PATH=/usr/share/augustus/config
./run.sh
# or step by step:
python fetch_data.py     # genome + reference annotation (public)
python assembly_qc.py    # contiguity + composition  -> results/qc.json
python annotate.py       # AUGUSTUS per chromosome (resumable) -> results/genome.gff3
python validate.py       # sensitivity/precision vs reference  -> results/annotation.json
python figures.py        # figures/genome_overview.png
```
`annotate.py` is resumable: per-sequence outputs are cached in `work/`, so an
interrupted run continues where it stopped.

---
Data: *S. cerevisiae* R64-1-1 genome + Ensembl reference annotation (public).
Pipeline & figures © Nexilome.
Nexilome — Dr Irem Denizli · nexilome.bio · hello@nexilome.bio
