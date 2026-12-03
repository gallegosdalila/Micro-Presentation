cat > src/minhash.py <<'PYEOF'
"""
MinHash signatures for protein k-mer sets.

Each protein's k-mer set will be turned into a fixed length signature to be able to compare the 2 proteins at the same cost no matter what the length is.
titin (34,350 residues) and MAGE-A3 (314 residues) both end up as num_hashes integers to be compared given the same signature length.

It shuffles for MinHash and the first k-mer that is picked out is the first signature entry. Then it shuffles again and the next k-mer picked out is the next signature entry. 
And after all the first picks from each shuffle, that collection of first picks is known as the MinHash signature. Jaccard similarity will be estimated from that 
collection comparing how many of the picks matched another protein's picks from the same shuffles. Each shuffle is one hash function h(x) = (a*x + b) % PRIME, 
and what is stored is the smallest hash value.

For MinHash signature, every k-mer is hashed and only the smallest value is kept. The two proteins land on the same minimum as often as their Jaccard similarity
--> Pr[min h(A) = min h(B)] = J(A, B). Jaccard = (pieces both have) / (all the unique ones either one has). The fraction of matching signature positions would be an unbiased estimate of J.
"""

from __future__ import annotations

import functools

import numpy as np

from exact import exact_jaccard
from kmers import kmer_set


#CONSTANTS (lsh.py imports these)
PRIME: int = 2**31 - 1
DEFAULT_NUM_HASHES: int = 128   # signature length (num_bands * rows_per_band must equal this)
DEFAULT_SEED: int = 274


#HELPER FUNCTION
@functools.lru_cache(maxsize=None)
def _hash_params(num_hashes: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Draw the a and b coefficients for h(x) = (a*x + b) % PRIME"""
    raise NotImplementedError


#FUNCTION (one protein's k-mer set --> one signature)
def minhash_signature(
    kmers: set[int],
    num_hashes: int = DEFAULT_NUM_HASHES,
    seed: int = DEFAULT_SEED,
) -> np.ndarray:
    """Return the signature as num_hashes int64 values"""
    raise NotImplementedError


#FUNCTION (two signatures --> used to get estimated Jaccard)
def estimate_jaccard(sig_a: np.ndarray, sig_b: np.ndarray) -> float:
    """Estimate J from fraction of signature positions that match"""
    raise NotImplementedError


#FUNCTION (one signature per protein stored in matrix)
def build_signature_matrix(
    records: dict,
    k: int,
    num_hashes: int = DEFAULT_NUM_HASHES,
    seed: int = DEFAULT_SEED,
) -> tuple[list[str], np.ndarray]:
    """Build every signature at once from the records dict that load_fasta returns.
    Returns the accessions in row order, plus an (n_proteins x num_hashes) matrix."""
    raise NotImplementedError


#FUNCTION (Experiment 3: how close is estimate to truth?)
def estimation_error(
    records: dict,
    pairs: list[tuple[str, str]],
    k: int,
    num_hashes: int = DEFAULT_NUM_HASHES,
    seed: int = DEFAULT_SEED,
) -> float:
    """Mean absolute error against exact Jaccard."""
    raise NotImplementedError