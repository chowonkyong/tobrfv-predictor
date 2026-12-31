# ToBRFV Cluster Predictor

Cluster assignment for *Tomato brown rugose fruit virus* (ToBRFV) from a
nucleotide sequence, built for quarantine and epidemiological investigation
(방역 및 역학조사): paste a newly sequenced genome and the tool reports which
cluster it belongs to and which known genomes it is closest to.

## Cohort and cluster definition

- 520 sequence-verified complete genomes (clean cohort of the companion
  manuscript; alignment length 6,393 nt).
- 16 clusters, C1-C16, defined at 99.5% genome identity. C1 holds 439 of the
  520 genomes; the remaining clusters hold 1-23 genomes each.
- No Korean genome is in the cohort. The tool still assigns a new Korean
  sequence to its nearest cluster and genomes; country similarity is a
  6-mer profile comparison and is **not** evidence of geographic origin or
  introduction route.

## What it reports

- **Cluster call**: the cluster of the nearest reference genome when
  best-offset ungapped identity over the overlapping interval is at least
  99.5%, the manuscript cluster threshold. Below the threshold the tool
  reports "no cluster at 99.5% identity" instead of forcing a call, which
  flags a possible cluster not present in the cohort.
- **Five nearest reference genomes**: accession, cluster, country, host,
  year, identity and overlap length.
- **Completeness check**: length against the 6,393 nt genome, ambiguous
  bases, and a verdict. Fragment calls are provisional.
- **Country similarity** (top 5) and cluster centroid similarity (top 5,
  auxiliary evidence).

Note: ToBRFV diversity is very low (pi = 0.00379) and C1 is not
monophyletic, so genomes from different small clusters can be more than
99.5% identical to C1 genomes. Read the nearest-genome list together with
the cluster call.

Amino acid variant listing is not included: ToBRFV genes overlap on both
strands of a compact genome, so positional variant lists without a
gene-aware alignment would mislead.

## Run

Local web app:

```bash
pip install -r requirements.txt
streamlit run app.py
```

Command line (JSON output):

```bash
python3 predictor.py examples/example_sequences.fasta
```

Tests:

```bash
python3 tests/test_predictor.py
```

## Files

- `app.py` Streamlit interface; `predictor.py` core logic (standard library only)
- `model.json` 6-mer cluster and country centroids, thresholds
- `reference_genomes_1.fasta` ... `reference_genomes_4.fasta` 520 reference
  genomes, split below 1.1 MB each
- `reference_metadata.tsv` accession, cluster, country, host, year
- `examples/example_sequences.fasta` one C1 and one C2 genome
