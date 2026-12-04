import math as mt
import pathlib as pl
import random as rd
import itertools as it
import argparse as ap
from data_loader import AA_INDEX, ALPHABET_SIZE
from exact import (
    Fasta_loder,
    extract_vector_20,
    exact_jaccard,
    containment_jaccard,
)


# k-mer extraction
def encode_kmer(kmer: str) -> int:
    """Base 20 integer, most significant residue comes first."""
    value = 0
    for residue in kmer:
        value = value * ALPHABET_SIZE + AA_INDEX[residue]
    return value


def kmer_set(sequence: str, k: int) -> set[int]:
    
    out = set()
    
    for i in range(len(sequence) - k + 1):  
        kmer = sequence[i : i + k]
        if all(residue in AA_INDEX for residue in kmer):
            out.add(encode_kmer(kmer))
    return out


def kmer_saturation(seqs: list[str], max_k: int = 10) -> None:
    print(f"{'k':>2} | {'Unique k-mers':>14} | {'Saturation':>10}")
    print("-" * 34)

    for k in range(1, max_k + 1):
        unique_kmers = set()
        for s in seqs:
            unique_kmers.update(kmer_set(s, k))
        saturation = len(unique_kmers) / (ALPHABET_SIZE**k)
        print(f"{k:>2} | {len(unique_kmers):>14,} | {saturation:>9.2%}")


def correct_pep_pairs(proteome: dict[str, str]) -> None:
    # 9-mer peptide pairs (Clinical)
    # Pair A:
    # MAGE-A3 VS Cardiac Titin cross-reaction (6 intersection / 12 union)
    assert "EVDPIGHLY" in proteome["P43357"] and "ESDPIVAQY" in proteome["Q8WZ42"]

    jaccard_mage_titin = exact_jaccard(extract_vector_20("EVDPIGHLY"), extract_vector_20("ESDPIVAQY"))
    containment_mage_titin = containment_jaccard(extract_vector_20("EVDPIGHLY"), extract_vector_20("ESDPIVAQY"))

    assert mt.isclose(jaccard_mage_titin, 6 / 12, rel_tol=1e-9)
    assert mt.isclose(containment_mage_titin, 6 / 9, rel_tol=1e-9)

    # Pair B:
    # Oxytocin vs Vasopresin 9-mers(7 intersection/ 11 union)
    jaccard_vaso_oxy = exact_jaccard(extract_vector_20("CYIQNCPLG"), extract_vector_20("CYFQNCPRG"))
    assert mt.isclose(jaccard_vaso_oxy, 7 / 11, rel_tol=1e-9)

    # Full proteins compared here
    v_mage3 = extract_vector_20(proteome["P43357"])
    v_titin = extract_vector_20(proteome["Q8WZ42"])

    # ID by self comparison
    assert exact_jaccard(v_mage3, v_mage3) == 1.0
    jaccard_full = exact_jaccard(v_mage3, v_titin)
    containment_full = containment_jaccard(v_mage3, v_titin)
    assert jaccard_full < 0.02 and containment_full > 0.95

    print(
        f"[PASS] Clinical 9-mers -> MAGE-A3/Titan: {jaccard_mage_titin:.4f} (6/12) |"
        f" Oxy/Vaso: {jaccard_vaso_oxy:.4f} (7/11)"
    )

    print(
        f"[PASS] Full Proteins ->  MAGE-A3/Titan Exact: {jaccard_full:.4f} |"
        f"Containment: {containment_full:.4f}"
    )


def reference_build(proteome: dict[str, str], k: int = 6, n_randos: int = 300) -> dict[tuple[str, str], float]:
    ref_sequences = ["P43357", "Q8WZ42", "P43355", "P43361"]
    seq_pool = [prot_id for prot_id in ref_sequences if prot_id in proteome]

    seq_pool += rd.Random(42).sample([prot for prot in proteome if prot not in seq_pool], k=n_randos)

    kmers = {
        prot_id: kmer_set(proteome[prot_id], k)
        for prot_id in seq_pool
    }

    return {
        (a, b): len(kmers[a] & kmers[b]) / len(kmers[a] | kmers[b])
        for a, b in it.combinations(seq_pool, 2)
        if kmers[a] or kmers[b]
    }


def main() -> int:
    parser = ap.ArgumentParser()
    parser.add_argument("--fasta", type=pl.Path, default=pl.Path("data/human_proteome_reviewed.fasta"))
    parser.add_argument("--k", type=int, default=6)
    parser.add_argument("--saturation", action="store_true")
    args = parser.parse_args()

    if not args.fasta.exists():
        print(f"ERROR: FASTA file not located at {args.fasta}. Run download_proteome.py first.")
        return 1
    proteome = Fasta_loder(args.fasta)

    if args.saturation:
        kmer_saturation(list(proteome.values()))

    correct_pep_pairs(proteome)
    ref = reference_build(proteome, k=args.k)
    print(f"Built {len(ref):,} floor reference pairs (k={args.k}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
