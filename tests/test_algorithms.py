"""
tests for algorithm: k-mer encoding, exact similarity, MinHash signatues, and LSH banding 

run from repo root: python -m pytest tests/test_algorithms.py -v
"""

from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from kmers import encode_kmer, kmer_set
from exact import exact_jaccard, containment
from minhash import DEFAULT_SEED, PRIME, _hash_params, minhash_signature, estimate_jaccard
from lsh import LSHIndex, candidate_probability

def test_kmer_encoding():
    assert encode_kmer("AC") == 1
    assert encode_kmer("CA") == 20
    assert encode_kmer("YYYYY") == 20**5 - 1


def test_kmer_extraction():
    assert kmer_set("ACDEF", 4) == {encode_kmer("ACDE"), encode_kmer("CDEF")}
    assert len(kmer_set("AAAAAAAA", 4)) == 1
    assert kmer_set("ACD", 4) == set()
    assert kmer_set("ACDEXFGHI", 4) == {encode_kmer("ACDE"), encode_kmer("FGHI")}


def test_exact_similarity():
    a, b = {1, 2, 3}, {2, 3, 4, 5}
    assert exact_jaccard(a, b) == pytest.approx(2 / 5)
    assert exact_jaccard(a, a) == 1.0
    assert exact_jaccard(a, {9}) == 0.0
    assert containment(a, b) == pytest.approx(2 / 3)
    assert containment(b, a) == 0.5
    assert exact_jaccard(set(), set()) == 0.0
    assert containment(set(), b) == 0.0


@pytest.mark.parametrize("k, expected", [(2, 2/14), (3, 1/13), (4, 0), (5, 0), (6, 0)])
def test_clinical_peptides(k, expected):
    mage = kmer_set("EVDPIGHLY", k)
    titin = kmer_set("ESDPIVAQY", k)
    assert exact_jaccard(mage, titin) == pytest.approx(expected)


def test_minhash_signature():
    kmers = {1, 5, 10, 20}
    sig = minhash_signature(kmers, 128, DEFAULT_SEED)
    assert sig.shape == (128,)
    assert sig.dtype == np.int64
    assert np.array_equal(sig, minhash_signature(kmers, 128, DEFAULT_SEED))
    assert estimate_jaccard(sig, sig) == 1.0
    #check the vectorized code against a direct calculation
    a, b = _hash_params(128, DEFAULT_SEED)
    expected = [min((int(ai)*x + int(bi)) % PRIME for x in kmers)
                for ai, bi in zip(a, b)]
    assert np.array_equal(sig, expected)


def test_minhash_estimation():
    a, b = set(range(100)), set(range(50, 150))
    estimates = []
    for seed in range(274, 294):
        sa = minhash_signature(a, 128, seed)
        sb = minhash_signature(b, 128, seed)
        estimates.append(estimate_jaccard(sa, sb))
    #approx est are not expected to equal exact Jaccard
    assert np.mean(estimates) == pytest.approx(exact_jaccard(a, b), abs=0.10)


def test_lsh_banding():
    index = LSHIndex(3, 2)
    query = np.array([3, 8, 2, 5, 9, 1], dtype=np.int64)
    match = np.array([3, 8, 7, 5, 9, 6], dtype=np.int64)
    no_match = np.array([3, 4, 2, 7, 9, 6], dtype=np.int64)
    index.add("B", match)
    index.add("C", no_match)
    assert index.query(query) == {"B"}
    assert estimate_jaccard(query, match) == pytest.approx(4/6)
    with pytest.raises(ValueError):
        index.query(query[:-1])


def test_empty_signature():
    empty = minhash_signature(set(), 128, DEFAULT_SEED)
    assert np.all(empty == PRIME)
    assert estimate_jaccard(empty, empty) == 0.0
    index = LSHIndex(64, 2)
    index.add("empty", empty)
    assert index.query(empty) == set()
    assert all(not table for table in index.tables)


def test_lsh_probability():
    assert candidate_probability(0, 32, 4) == 0.0
    assert candidate_probability(1, 32, 4) == 1.0
    assert candidate_probability(0.5, 32, 4) == pytest.approx(1 - (1 - 0.5**4)**32)
    assert candidate_probability(0.3, 64, 2) > candidate_probability(0.3, 32, 4)