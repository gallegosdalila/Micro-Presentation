# MinHash + LSH for Protein Similarity Screening 

## Overview 
This project implements MinHash and Local-Sensitivity Hashing(LSH) in Python to identify proteins with similar amino acid sequences in the human proteome. 

MinHash estimates Jaccard similarity using compact signatures, while LSH allows for the retrieval of candidate proteins. We compare the results against exact Jaccard similarity to evaluate accuracy, retrieval performance, and computational efficiency.

The biological application focuses on MAGE-A family proteins and published cases of off-target recognition in engineered T-cell therapy. The goal is to evaluate how sequence similarity screening can identify candidates for further probing while also examining the limitations of this approach. 

This implementation is intended for computational similarity screening; it does not predict or confirm biological cross-reactivity. 

## Dataset 

The primary dataset is the reviewed human reference proteome from UniProt (Swiss-Prot), containing 20,414 canonical protein sequences (UniProt release 2026_04, downloaded 2026-11-22).

Development and testing use a smaller dataset of 50 protein sequences (`data/test_subset.fasta`) before scaling to the full proteome.

The test dataset includes:
- MAGE-A family proteins
- Titin
- Unrelated proteins for comparison
- Synthetic sequences for correctness testing

Dataset details, including the UniProt release, download date, sequence count, and preprocessing decisions, are documented in [`data/README.md`](data/README.md).

## Computational Approach 

Our approach: 

Protein sequences → K-mer sets → MinHash signatures → LSH candidate retrieval → Exact Jaccard verification

The main components are:

K-mer generation: Divide protein sequences into overlapping subsequences of length k and represent each protein as a set of unique k-mers.

Exact Jaccard similarity: Calculate similarity between k-mer sets to establish reference values for evaluating MinHash and LSH.

MinHash: Generate fixed length signatures to estimate Jaccard similarity.

Locality Sensitive Hashing (LSH): Use signature banding and hash buckets to retrieve candidate proteins without comparing against every protein in the dataset.

Evaluation: Compare approximate results against exact similarity and assess retrieval accuracy, computational efficiency, and biological limitations.

## Repo Structure

```text
Micro-Presentation/
│
├── README.md
├── requirements.txt
├── .gitignore
│
├── src/
│   ├── data_loader.py
│   ├── kmers.py
│   ├── exact.py
│   ├── minhash.py
│   └── lsh.py
│
├── experiments/
│   ├── kmer_exp.py
│   ├── minhash_exp.py
│   └── exp4_lsh_retrieval.py
│
├── tests/
│   ├── test_algorithms.py
│   └── test_data_loader.py
│
├── data/
│   ├── README.md
│   ├── download_proteome.py
│   ├── make_test_subset.py
│   ├── test_subset.fasta
│   ├── test_subset_expected.json
│   └── dataset_provenance.json
│
├── docs/
│   ├── references.md
│   └── contributions.md
│   └── presentation_slides.pdf
│
├── notebooks/
│   └── demo.ipynb
│
└── results/
    └── figures/
```

### Project Components 

| Component | Main Files |
|---|---|
| Data loading and FASTA parsing | `src/data_loader.py`, `data/download_proteome.py` |
| K-mer generation and exact similarity | `src/kmers.py`, `src/exact.py`, `experiments/kmer_exp.py` |
| MinHash | `src/minhash.py`, `experiments/minhash_exp.py` |
| LSH | `src/lsh.py`, `experiments/exp4_lsh_retrieval.py` |
| Integration and benchmarking | `notebooks/demo.ipynb` |
| Testing | `tests/test_algorithms.py`, `tests/test_data_loader.py` |

## Setup Instructions

### Requirements

- **Python 3.9 or later**
- `pytest` for the test suite
- `numpy`
- `scipy`
- `matplotlib`

Everything else uses the Python standard library.

### Installation

```bash
git clone https://github.com/gallegosdalila/Micro-Presentation.git
cd Micro-Presentation
pip install -r requirements.txt
```

`requirements.txt` contains:

```
numpy
scipy
matplotlib
pytest
```

### Getting the data
The 50-sequence test set (`data/test_subset.fasta`) is already in the repo -- no download required.

For the full proteome:

```bash
python data/download_proteome.py
```

To rebuild the test subset from the full proteome:

```bash
python data/make_test_subset.py
```
Dataset details and preprocessing decisions are in [`data/README.md`](data/README.md).

## Running the code

All commands are run from the repository root. Each script puts `src` on the import path itself. 

### Demo notebook

```bash
jupyter notebook notebooks/demo.ipynb
```

Runs the full pipeline on the test subset: loads the sequences, builds k-mer sets, MinHash signatures and the LSH index, queries MAGE-A3, verifies the candidates with exact Jaccard, reports recall and runtime, and compares the clinical peptide pair. This is the main demonstration.

### Dataset load report

```bash
python src/data_loader.py data/test_subset.fasta
python src/data_loader.py data/human_proteome_reviewed.fasta  # full proteome
```
prints sequence count, length range, non-standard residue counts and exact-duplicate sequences. 

### K-mer extraction & clinical peptide comparisons

```bash
python src/kmers.py --fasta data/test_subset.fasta --k 4
python src/kmers.py --fasta data/test_subset.fasta --k 4 --saturation
```

Reports exact Jaccard and containment for the clinical peptide pairs (MAGE-A3/titin, oxytocin/vasopressin), the whole MAGE-A3 vs titin protein comparison, and builds the exact-similarity reference pairs. `--saturation` adds the k-mer space saturation table.

### Experiment 1: k-mer length and length asymmetry

```bash
python experiments/kmer_exp.py
```

Prints k-mer space saturation for k = 2 to 6, and mean exact Jaccard against mean containment across all protein pairs in the test subset. Shows why short k-mers saturate and how containment and Jaccard diverge with sequence length. 

### Experiment 3 - MinHash Accuracy

```bash
python experiments/minhash_exp.py --fasta data/test_subset.fasta
python experiments/minhash_exp.py --fasta data/human_proteome_reviewed.fasta
```

Options: `--k` (default 5), `--sample` (proteins to sample from the full proteome, default 6000), `--seed` (default 42), `--outdir` (default `results/figures`).

Bins protein pairs by exact Jaccard, then reports mean absolute error at 32, 64 and 128 hash functions against the theoretical standard error. Binning here matters: 
- random protein pairs sit near zero similarity, so an un-binned average would hide how the estimator behaves on the pairs you actually care about.

Writes `results/figures/exp3_accuracy_scatter.png` and `exp3_error_by_signature_size.png`.

### Experiment 4 - LSH retrieval

```bash
python experiments/exp4_lsh_retrieval.py
```

Runs on the test subset. Compares 4 bands/rows splits of the 128-value signature, averaged over 20 hash seeds, reporting recall and candidates per query against the exact-Jaccard answer key and against the S-curved prediction 1 - (1 - J^r)^b.

writes `results/figures/exp4_scurve.png`.

### Running the tests

```bash
pytest tests/ -v
```
`tests/test_data_loader.py` covers the data layer: alphabet contract, base-20 encoding round-trip, FASTA header parsing, k-mer and Jaccard rules, and the synthetic ground-truth values in `data/test_subset_expected.json`. No download needed. 

`tests/test_algorithms.py` covers kmers.py, exact.py, minhash.py and lsh.py: k-mer encoding and extraction, exact Jaccard and containment, the clinical peptide values, MinHash signature construction and estimation, and LSH banding and retrieval probability.

## Experiments
The implementation was tested using a smaller dataset before moving to the full human proteome.

Core evaluations:

- Exact Jaccard similarity: Verify similarity calculations using selected protein sequences.

MinHash accuracy: Compare estimated Jaccard similarity against exact values.

- LSH retrieval: Evaluate candidate retrieval and recall.

- Biological case study: Apply the approach to MAGE-A family proteins and examine the limitations illustrated by the MAGE-A3/titin example.

## Advantages and Limitations 
MinHash and LSH can help narrow down which proteins to compare by estimating sequence similarity and retrieving potential matches without checking every protein individually.

Advantages:
- MinHash uses fixed length signatures to estimate Jaccard similarity, reducing the cost of repeated comparisons.
- LSH can reduce the number of proteins that need to be compared directly.
Signatures and indexes can be reused for multiple queries.
- Parameters can be adjusted to balance recall, candidate count, and computational cost.

Limitations:
- MinHash estimates Jaccard similarity so the results may differ from exact values
- LSH does not guarantee that every similar protein will be retrieved
- Exact k-mer matching does not account for amino acid substitutions
- Whole protein comparisons may miss short, biologically relevant peptide similarities
- Sequence similarity alone cannot establish T-cell cross reactivity

The MAGE-A family and MAGE-A3/titin examples help examine these limitations using biological sequences.

### Parameters

- **K-mer length:** k = 5
- **Signature length:** 128 hash functions
- **LSH banding:** 64 bands x 2 rows, selected from the measured MAGE-A family similarities
- **True match threshold:** exact Jaccard >= 0.3
- **Hash family:** `h(x) = (a * x + b) % p`, with `p = 2**31 - 1`. Uses `np.int64` to avoid overflow. `a` and `b` are generated from a fixed random seed (274), with `1 <= a < p` and `0 <= b < p`. The same coefficients are used for all proteins. Encoded k-mers satisfy `0 <= x < p`.
- **Signature dtype:** `np.int64`.
- **Empty k-mer sets:** The MinHash signature is filled with `p` as a placeholder. Empty signatures are not added to the LSH index.
- **Empty Jaccard sets:** `exact_jaccard()` returns `0.0` if both sets are empty.
- **Empty containment:** `containment()` returns `0.0` if the query set is empty.
- **Discarded k-mers:** K-mers containing residues outside the 20 standard amino acids are discarded. Protein records are retained even when the resulting k-mer set is empty.

### LSH Constraint

`num_bands * rows_per_band` must equal `num_hashes`.

If the signature length doesn't match the LSH settings, a `ValueError` is raised.


## Function Interfaces

```python
# K-mer generation and exact similarity
kmer_set(sequence: str, k: int) -> set[int]
exact_jaccard(a: set[int], b: set[int]) -> float
containment(a: set[int], b: set[int]) -> float

# MinHash
minhash_signature(
    kmers: set[int],
    num_hashes: int,
    seed: int
) -> np.ndarray

estimate_jaccard(sig_a: np.ndarray, sig_b: np.ndarray) -> float

# LSH
class LSHIndex:
    def __init__(self, num_bands: int, rows_per_band: int):
        ...

    def add(self, seq_id: str, signature: np.ndarray) -> None:
        ...

    def query(self, signature: np.ndarray) -> set[str]:
        ...

candidate_probability(j, b: int, r: int) -> np.ndarray
```
## Presentation

- [Presentation Slides](docs/presentation_slides.pdf)
- [Team Contributions](docs/contributions.md)

## References

This project uses published clinical studies, algorithm references, and protein sequence data from UniProt.

The full reference list, including how each source is used in the project, is available in [docs/references.md](docs/references.md).

Individual contributions are listed in [docs/contributions.md](docs/contributions.md).