"""
MinHash signatures for protein k-mer sets.

Each protein's k-mer set will be turned into a fixed length signature to be able to compare the 2 proteins at the same cost no matter what the length is.
titin (34,350 residues) and MAGE-A3 (314 residues) both end up as num_hashes integers to be compared given the same signature length.

It shuffles for MinHash and the first k-mer that is picked out is the first signature entry. Then it shuffles again and the next k-mer picked out is the next signature entry.
And after all the first picks from each shuffle, that collection of first picks is known as the MinHash signature. Jaccard similarity will be estimated from that
collection comparing how many of the picks matched another protein's picks from the same shuffles. Each shuffle is one hash function h(x) = (a*x + b) % PRIME,
and what is stored is the smallest hash value.

Since the two proteins land on the same minimum as often as their Jaccard similarity, the fraction of matching signature positions would be an unbiased estimate of it.
"""

from __future__ import annotations

import functools

import numpy as np

from exact import exact_jaccard
from kmers import kmer_set


#CONSTANTS (NISA READ!!! lsh.py imports these constants)
PRIME: int = 2**31 - 1
DEFAULT_NUM_HASHES: int = 128   # !!!signature length (num_bands * rows_per_band must equal this)!!!
DEFAULT_SEED: int = 274


#HELPER FUNCTION
# lru_cache gives same arrays to every caller so must be frozen
@functools.lru_cache(maxsize=None)
def _hash_params(num_hashes: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Draw the a and b coefficients for h(x) = (a*x + b) % PRIME"""
    ran_gen = np.random.default_rng(seed)   # same a and b every run

    a = ran_gen.integers(1, PRIME, size=num_hashes, dtype=np.int64)
    b = ran_gen.integers(0, PRIME, size=num_hashes, dtype=np.int64)

    a.flags.writeable = False
    b.flags.writeable = False
    return a, b


#FUNCTION 
# run num_hashes over k-mers at once, keep smallest result from each hash function
def minhash_signature(
    kmers: set[int],
    num_hashes: int = DEFAULT_NUM_HASHES,
    seed: int = DEFAULT_SEED,
) -> np.ndarray:
    """Return the signature as num_hashes int64 values"""
    a, b = _hash_params(num_hashes, seed)

    # fill protein shorter than kw/ PRIME as placeholder since it has no k-mers
    if not kmers:
        return np.full(num_hashes, PRIME, dtype=np.int64)

    x = np.fromiter(kmers, dtype=np.int64, count=len(kmers))   # (the k-mers as one array)

    if x.max() >= PRIME:
        raise ValueError(f"encoded k-mer {x.max()} >= PRIME ({PRIME}); k is too large")

    # all k-mers get hashed by all num_hashes functions at once instead of looping
    hashed = (np.outer(a, x) + b[:, None]) % PRIME

    return hashed.min(axis=1)


#FUNCTION (count how many of the positions are identical then divide by # positions to get Jaccard estimate = fraction.
def estimate_jaccard(sig_a: np.ndarray, sig_b: np.ndarray) -> float:
    """Estimate J from fraction of signature positions that match"""
    if sig_a.size != sig_b.size:
        raise ValueError(f"signature lengths differ: {sig_a.size} vs {sig_b.size}")

    if np.all(sig_a == PRIME) and np.all(sig_b == PRIME):
        return 0.0
    
    # compares position by position and returns a boolean for each # averages to get match ratio
    return float(np.mean(sig_a == sig_b))


#FUNCTION (one signature per protein then stored in matrix)
def build_signature_matrix(
    records: dict,
    k: int,
    num_hashes: int = DEFAULT_NUM_HASHES,
    seed: int = DEFAULT_SEED,
) -> tuple[list[str], np.ndarray]:
    """Building every signature from records dict that load_fasta returns"""
    accessions = list(records)   # makes sure row i is always accessions[i])
    signatures = np.empty((len(accessions), num_hashes), dtype=np.int64)

    for row, accession in enumerate(accessions):
        signatures[row] = minhash_signature(
            kmer_set(records[accession].sequence, k), num_hashes, seed
        )

    return accessions, signatures


#FUNCTION How close estimate is to reality
def estimation_error(
    records: dict,
    pairs: list[tuple[str, str]],
    k: int,
    num_hashes: int = DEFAULT_NUM_HASHES,
    seed: int = DEFAULT_SEED,
) -> float:
    """Mean absolute error against exact Jaccard."""
    wanted = {accession for pair in pairs for accession in pair}

    # both get cached so each protein is only tokenized and hashed one time
    kmer_sets = {acc: kmer_set(records[acc].sequence, k) for acc in wanted}
    signatures = {
        acc: minhash_signature(kmers, num_hashes, seed) for acc, kmers in kmer_sets.items()
    }

    errors = [
        abs(estimate_jaccard(signatures[x], signatures[y])
            - exact_jaccard(kmer_sets[x], kmer_sets[y]))
        for x, y in pairs
    ]
    return float(np.mean(errors))

