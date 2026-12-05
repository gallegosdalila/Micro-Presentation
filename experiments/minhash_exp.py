"""Experiment 3: MinHash accuracy against exact Jaccard.

Questions Answered:

  1. How close are MinHash estimates to exact Jaccard?
  2. How does that change with signature size (32 / 64 / 128 hash functions)?
  3. Does the observed error match the theoretical standard error,
     SE = sqrt(J * (1 - J) / n)?

Makes sure when measuring error of proteins, it doesn't pick them at random since their Jaccard would likely be nearly 0. Nobody runs MinHash to confirm two random proteins are different. You run it to find the similar ones. We want to answer when two proteins genuinely are similar, how close is the estimate? We'll be doing this by sorting  before actually measuring. We'll be computing the exact Jaccard for each protein pair first, then bin them by similarity and report the error within each bin.

Usage:
    python3 experiments/minhash_exp.py --fasta data/human_proteome_reviewed.fasta
"""

from __future__ import annotations

import argparse
import pathlib
import random
import sys
import time

# from repo root as: python3 experiments/minhash_exp.py
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp

from data_loader import load_fasta
from exact import exact_jaccard
from kmers import kmer_set
from minhash import DEFAULT_SEED, PRIME, _hash_params, minhash_signature

SIGNATURE_SIZES: tuple[int, ...] = (32, 64, 128)  # 3 sizes
SIMILARITY_BINS: tuple[tuple[float, float], ...] = (
    (0.001, 0.1), (0.1, 0.3), (0.3, 0.6), (0.6, 1.01)
)
PAIRS_PER_BIN: int = 150  # chose random value just to average out randomness
LARGEST_SIZE: int = SIGNATURE_SIZES[-1]


#FUNCTION (the plain, unoptimized version)
def minhash_signature_simple(kmer_set_in: set[int], num_hashes: int, seed: int) -> list[int]:
    """Regular MinHash w/ one Python loop per hash function."""
    a, b = _hash_params(num_hashes, seed)

    signature = []
    for i in range(num_hashes):
        smallest = PRIME
        for x in kmer_set_in:
            value = (int(a[i]) * x + int(b[i])) % PRIME
            if value < smallest:
                smallest = value
        signature.append(smallest)
    return signature


def estimate(sig_a: np.ndarray, sig_b: np.ndarray) -> float:
    return float(np.mean(sig_a == sig_b))


def stratified_pairs(
    kmer_sets: dict[str, set[int]], k: int, n_sample: int, rng: random.Random
) -> dict[str, list[tuple[str, str]]]:
    """Computes Jaccard for every pair of proteins within the sample. Instead of looping over millions pairs, sped up by building a 0/1 matrix and let one sparse matrix multiply produce every intersection count at once"""
    # pick sample
    accessions = list(kmer_sets)
    rng.shuffle(accessions)
    accessions = accessions[:n_sample]

    # Build the 0/1 matrix
    rows = np.repeat(np.arange(len(accessions)), [len(kmer_sets[a]) for a in accessions])
    cols = np.fromiter((x for a in accessions for x in kmer_sets[a]), dtype=np.int64)
    # Hands scipy list
    matrix = sp.csr_matrix(
        (np.ones(cols.size, dtype=np.int32), (rows, cols)),
        shape=(len(accessions), 20**k),
    )
    # for union must know how many k-mers each protein has
    sizes = np.array([len(kmer_sets[a]) for a in accessions])

    binned: dict[str, list[tuple[str, str]]] = {f"{lo:g}-{hi if hi <= 1 else 1:g}": []
                                                for lo, hi in SIMILARITY_BINS}

    # multiply 1000 proteins at a time to chunk to keep memory bounded
    for start in range(0, len(accessions), 1000):
        found = (matrix[start:start + 1000] @ matrix.T).tocoo()
        i, j, shared = found.row + start, found.col, found.data
        # Drop dups and self-pairs
        upper = i < j
        i, j, shared = i[upper], j[upper], shared[upper]
        jaccard = shared / (sizes[i] + sizes[j] - shared)

        for (lo, hi), name in zip(SIMILARITY_BINS, binned):
            picked = (jaccard >= lo) & (jaccard < hi)
            for x, y in zip(i[picked], j[picked]):
                if len(binned[name]) < PAIRS_PER_BIN:
                    binned[name].append((accessions[x], accessions[y]))
    return binned


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", type=pathlib.Path,
                        default=pathlib.Path("data/human_proteome_reviewed.fasta"))
    parser.add_argument("--k", type=int, default=5)
    parser.add_argument("--sample", type=int, default=20414,
                        help="proteins to draw the stratified pairs from")
    parser.add_argument("--seed", type=int, default=42,
                        help="seed for choosing which proteins go in the sample")
    parser.add_argument("--outdir", type=pathlib.Path, default=pathlib.Path("results/figures"))
    args = parser.parse_args()

    if not args.fasta.exists():
        print(f"ERROR: no FASTA at {args.fasta}. Run data/download_proteome.py first.")
        return 1

    records, report = load_fasta(args.fasta)
    print(report.summary(), "\n")

    print(f"building k-mer sets (k={args.k}) ...")
    kmer_sets = {acc: kmer_set(rec.sequence, args.k) for acc, rec in records.items()}

    probe = next(acc for acc in kmer_sets if 50 < len(kmer_sets[acc]) < 400)
    check_n = SIGNATURE_SIZES[0]
    assert (np.array(minhash_signature_simple(kmer_sets[probe], check_n, DEFAULT_SEED))
            == minhash_signature(kmer_sets[probe], check_n, DEFAULT_SEED)).all()
    print(f"[PASS] simple and vectorized MinHash AGREE on {probe}\n")

    rng = random.Random(args.seed)
    binned = stratified_pairs(kmer_sets, args.k, args.sample, rng)

    # --- Error between MinHash estimate and exact Jaccard per bin per signature size plus theoretical SE ---
    # error the formula SE = sqrt([J(1-J)/n]) predicts
    # build table header
    header = f"{'exact J':<12}{'pairs':>7}"
    for n in SIGNATURE_SIZES:
        header += f"{'n=' + str(n):>12}"
    header += f"{'theory n=' + str(LARGEST_SIZE):>14}"
    print(header)

    results: dict[int, list[float]] = {n: [] for n in SIGNATURE_SIZES}
    theory, scatter = [], {n: ([], []) for n in SIGNATURE_SIZES}

    for name, pairs in binned.items():
        truth = np.array([exact_jaccard(kmer_sets[x], kmer_sets[y]) for x, y in pairs])
        row = []
        for n in SIGNATURE_SIZES:
            sigs = {a: minhash_signature(kmer_sets[a], n, DEFAULT_SEED)
                    for a in {a for pair in pairs for a in pair}}
            est = np.array([estimate(sigs[x], sigs[y]) for x, y in pairs])
            mae = float(np.mean(np.abs(est - truth)))
            results[n].append(mae)
            row.append(mae)
            scatter[n][0].extend(truth)
            scatter[n][1].extend(est)
        # mean absolute deviation of a Bernoulli mean is about 0.8 * SE
        se = float(np.mean(np.sqrt(truth * (1 - truth) / LARGEST_SIZE))) * 0.8
        theory.append(se)
        print(f"{name:<12}{len(pairs):>7}" + "".join(f"{v:>12.4f}" for v in row) + f"{se:>14.4f}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    labels = list(binned)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), sharex=True, sharey=True)
    for ax, n in zip(axes, SIGNATURE_SIZES):
        ax.plot([0, 1], [0, 1], color="0.6", lw=1, ls="--", zorder=1, label="perfect estimate")
        ax.scatter(scatter[n][0], scatter[n][1], s=11, alpha=0.45,
                   color="#127C7A", edgecolors="none", zorder=2)
        ax.set_title(f"n = {n} hash functions", fontsize=11)
        ax.set_xlabel("exact Jaccard")
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal")
        ax.grid(alpha=0.25, lw=0.6)
    axes[0].set_ylabel("MinHash estimate")
    axes[0].legend(fontsize=9, loc="upper left")
    fig.suptitle(f"MinHash estimate vs exact Jaccard (human proteome, k = {args.k})", fontsize=12)
    fig.tight_layout()
    fig.savefig(args.outdir / "exp3_accuracy_scatter.png", dpi=200)

    fig, ax = plt.subplots(figsize=(8, 4.6))
    width, xpos = 0.26, np.arange(len(labels))
    for offset, n in enumerate(SIGNATURE_SIZES):
        ax.bar(xpos + (offset - 1) * width, results[n], width,
               label=f"n = {n}", color=["#BFDCDA", "#127C7A", "#1B2A41"][offset])
    ax.plot(xpos, theory, "o--", color="#E4572E", lw=1.5, ms=5,
            label=f"theory, n = {LARGEST_SIZE}")
    ax.set_xticks(xpos); ax.set_xticklabels(labels)
    ax.set_xlabel("exact Jaccard of the pair")
    ax.set_ylabel("mean absolute error")
    ax.set_title("MinHash estimation error is largest for mid-similarity pairs", fontsize=12)
    ax.legend(fontsize=9); ax.grid(axis="y", alpha=0.25, lw=0.6)
    fig.savefig(args.outdir / "exp3_error_by_signature_size.png", dpi=200)

    print(f"\n{'n':>5}{'build time (s)':>16}{'signature memory':>20}")
    sample = list(kmer_sets.values())
    for n in SIGNATURE_SIZES:
        start = time.perf_counter()
        for ks in sample:
            minhash_signature(ks, n, DEFAULT_SEED)
        elapsed = time.perf_counter() - start
        nbytes = len(records) * n * 8
        print(f"{n:>5}{elapsed:>16.1f}{nbytes / 1e6:>17.1f} MB")

    print(f"\nfigures written to {args.outdir}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())