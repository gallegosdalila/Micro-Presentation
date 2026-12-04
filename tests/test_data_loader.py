"""
Test for the data layer: parsing, alphabet, duplicate detection, non-standard residue handling,
and synthetic ground truth values.

Run with: pytest tests/test_data_loader.py -v

These tests run without downloading the full proteome.
"""

from __future__ import annotations

import json
import pathlib
import sys

import pytest 

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from data_loader import (
    AA_INDEX,
    ALPHABET_SIZE,
    NON_STANDARD_AA,
    STANDARD_AA,
    load_fasta,
    parse_header,
    reference_decode,
    reference_encode,
    reference_jaccard,
    reference_kmer_set,
)

SUBSET = ROOT / "data" / "test_subset.fasta"
EXPECTED = ROOT / "data" / "test_subset_expected.json"


# --- alphabet -- #

def test_alphabet_unique():
    assert len(STANDARD_AA) == 20
    assert len(set(STANDARD_AA)) == 20
    assert ALPHABET_SIZE == 20

def test_alphabet_ordering_fixed():
    """If fails, every encoded kmer value changes meaning"""
    assert STANDARD_AA == "ACDEFGHIKLMNPQRSTVWY"
    assert AA_INDEX["A"] == 0
    assert AA_INDEX["Y"] == 19

def test_std_nonstd_nooverlap():
    assert not (set(STANDARD_AA) & NON_STANDARD_AA)
    

# -- encoding -- #

@pytest.mark.parametrize("kmer", ["AAAA", "ACDE", "YYYY", "WYAC", "MNPQ"])
def test_encode_decode_trip(kmer):
    assert reference_decode(reference_encode(kmer), len(kmer)) == kmer

def test_encode_fits_range():
    assert reference_encode("AAAA") == 0
    assert reference_encode("YYYY") == 20**4 -1
    assert reference_encode("YYYYY") == 20**5 -1
    assert 20**5 -1 < 2**31 # fit 32-bit int

def test_encode_for_k2():
    seen = {reference_encode(a + b) for a in STANDARD_AA for b in STANDARD_AA}
    assert len(seen) == 400


# -- header parsing -- #

def test_parse_uniprot_header():
    acc, name, desc = parse_header(
       ">sp|P43357|MAGA3_HUMAN Melanoma-associated antigen 3 "
       "OS=Homo sapiens OX=9606 GN=MAGEA3 PE=1 SV=1" 
    )
    assert acc == "P43357"
    assert name == "MAGA3_HUMAN"
    assert desc == "Melanoma-associated antigen 3"
    assert "OS=" not in desc


def test_parse_NOT_uniprot_header():
    acc, name, desc = parse_header(">SYN_IDENT_A synthetic identical pair")
    assert acc == "SYN_IDENT_A"
    assert desc == "synthetic identical pair"


# -- reference k-mer generation -- #

def test_kmer_count_formula():
    """L - k + 1 positions before de-duplication, from section 3 in notes"""
    seq = "ACDEFGHIKL" # length 10 with no repeated kmers
    assert len(reference_kmer_set(seq, 4)) == len(seq) - 4 + 1

def test_kmers_are_duplicated():
    assert len(reference_kmer_set("AAAAAAAA", 4)) == 1

def test_sequence_shorter_than_k_give_empty():
    assert reference_kmer_set("ACD", 4) == set()

def test_sequence_exactly_k_give_kmer():
    assert reference_kmer_set("ACDE", 4) == {"ACDE"}

def test_nonstd_residues_are_excluded():
    kmers = reference_kmer_set("ACDEFGUHIKLM", 4)
    assert all("U" not in km for km in kmers)
    # theres 9 positions total, the 4 spanning "U" are dropped so leaves 5
    assert len(kmers) == 5

def test_all_nonstd_give_empty():
    assert reference_kmer_set("UUUUXXXX", 4) == set()


# -- reference jaccard -- #

def test_jaccard_identical():
    s = reference_kmer_set("ACDEFGHIKLMNPQRSTVWY", 4)
    assert reference_jaccard(s, s) == 1.0


def test_jaccard_disjoint():
    a = reference_kmer_set("AAAAAAAA", 4)
    b = reference_kmer_set("CCCCCCCC", 4)
    assert reference_jaccard(a, b) == 0.0

def test_jaccard_both_empty_zero_not_error():
    """Both empty defined as 0.0 in this case. Project convention is 0.0 so that short records do not raise."""
    assert reference_jaccard(set(), set()) == 0.0

def test_jaccard_symmetric():
    a = reference_kmer_set("ACDEFGHIKLMNPQ", 4)
    b = reference_kmer_set("GHIKLMNPQRSTVWY", 4)
    assert reference_jaccard(a, b) == reference_jaccard(b, a)

def test_jaccard_hand_computed():
    a, b = {1, 2, 3}, {2, 3, 4}
    assert reference_jaccard(a,b) == 2 / 4

# -- test subset itself -- #

@pytest.mark.skipif(not SUBSET.exists(), reason="run data/make_test_subset.py first")
class TestSubset:
    def test_loads(self):
        records, report = load_fasta(SUBSET)
        assert report.n_records == len(records)
        assert report.n_records > 0

    def test_case_study_proteins_present(self):
        records, _ = load_fasta(SUBSET)
        for acc in ("P43357", "P43365", "Q8WZ42"):
            assert acc in records, f"{acc} missing from the test subset"

    def test_titin_is_long(self):
        records, _ = load_fasta(SUBSET)
        assert records["Q8WZ42"].length > 30_000


    def test_synthetic_records_present(self):
        records, _ = load_fasta(SUBSET)
        syn = [a for a in records if a.startswith("SYN_")]
        assert len(syn) == 10

    def test_empty_kmer_records_are_retained(self):
        """records stay even when they yield no kmers"""
        records, _ = load_fasta(SUBSET)
        assert "SYN_TOO_SHORT" in records
        assert reference_kmer_set(records["SYN_TOO_SHORT"].sequence, 4) == set()

    def test_accessions_survive_round_trip(self):
        """write_fasta must emit headers that parse_header can read back"""
        records, _ = load_fasta(SUBSET)
        for acc in records:
            assert "|" not in acc, f"malformed accession {acc!r}"
            assert not acc.startswith(("sp", "syn")), f"db prefix leaked into {acc!r}"

    def test_accessions_are_unique(self):
        records, report = load_fasta(SUBSET)
        assert len(records) == report.n_records


@pytest.mark.skipif(not EXPECTED.exists(), reason="run data/make_test_subset.py first")
class TestGroundTruth:
    """check pipeline against precomputed ground truth"""
    @staticmethod
    def _load():
        expected = json.loads(EXPECTED.read_text())
        records, _ = load_fasta(SUBSET)
        return expected, records

    def test_kmer_set_sizes_match(self):
        expected, records = self._load()
        k = expected["k"]
        for acc, size in expected["kmer_set_sizes"].items():
            got = len(reference_kmer_set(records[acc].sequence, k))
            assert got == size, f"{acc}: expected {size} k-mers, got {got}"

    def test_pairwise_jaccard_match(self):
        expected, records = self._load()
        k = expected["k"] 
        for pair, vals in expected["pairwise_exact_jaccard"].items():
            a, b = pair.split("|")
            ka = reference_kmer_set(records[a].sequence, k)
            kb = reference_kmer_set(records[b].sequence, k)

            assert len(ka & kb) == vals["intersection"]
            assert len(ka | kb) == vals["union"]
            assert reference_jaccard(ka, kb) == pytest.approx(vals["jaccard"])

    def test_containment_assymetry(self):
        """MAGE-A limitation"""
        expected, records = self._load()
        k = expected["k"]
        short = reference_kmer_set(records["SYN_CONTAINED"].sequence, k)
        long_ = reference_kmer_set(records["SYN_CONTAINER"].sequence, k)
        assert short <= long_                           # fully contained
        assert len(short & long_) / len(short) == 1.0   # containment
        assert reference_jaccard(short, long_) < 1.0    # jaccard is not