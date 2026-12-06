import math as mt
import pathlib as pl
import random as rd
import itertools as it
import argparse as ap
from data_loader import AA_INDEX, ALPHABET_SIZE, load_fasta
from exact import exact_jaccard, containment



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


def correct_pep_pairs(proteome: dict[str, str], k: int = 4) -> None:
    # 9-mer peptide pairs (Clinical)
    # Pair A:
    # MAGE-A3 VS Cardiac Titin cross-reaction
    # 5 of 9 positions match but the longest identical run is 3 (DPI), so the two peptides share no k-mer at all at k >= 4
    assert "EVDPIGHLY" in proteome["P43357"] and "ESDPIVAQY" in proteome["Q8WZ42"]

    jaccard_mage_titin = exact_jaccard(kmer_set("EVDPIGHLY", k), kmer_set("ESDPIVAQY", k))
    containment_mage_titin = containment(kmer_set("EVDPIGHLY", k), kmer_set("ESDPIVAQY", k))

    assert mt.isclose(jaccard_mage_titin, 0.0, abs_tol=1e-9)
    assert mt.isclose(containment_mage_titin, 0.0, abs_tol=1e-9)

    # Pair B:
    # Oxytocin vs Vasopressin 9-mers. QNCP is the only shared 4-mer (1 intersection / 11 union),
    # and at k >= 5 they share nothing either.
    expected_vaso_oxy = 1 / 11 if k == 4 else 0.0
    jaccard_vaso_oxy = exact_jaccard(kmer_set("CYIQNCPLG", k), kmer_set("CYFQNCPRG", k))
    assert mt.isclose(jaccard_vaso_oxy, expected_vaso_oxy, abs_tol=1e-9)

    # Full proteins compared here
    v_mage3 = kmer_set(proteome["P43357"], k)
    v_titin = kmer_set(proteome["Q8WZ42"], k)

    # ID by self comparison
    assert exact_jaccard(v_mage3, v_mage3) == 1.0
    jaccard_full = exact_jaccard(v_mage3, v_titin)
    containment_full = containment(v_mage3, v_titin)
    assert jaccard_full < 0.02

    print(
        f"[PASS] Clinical 9-mers -> MAGE-A3/Titin: {jaccard_mage_titin:.4f} (no shared k-mers) |"
        f" Oxy/Vaso: {jaccard_vaso_oxy:.4f}"
    )

    print(
        f"[PASS] Full Proteins ->  MAGE-A3/Titan Exact: {jaccard_full:.4f} |"
        f"Containment: {containment_full:.4f}"
    )


def reference_build(proteome: dict[str, str], k: int = 6, n_randos: int = 300) -> dict[tuple[str, str], float]:
    ref_sequences = ["P43357", "Q8WZ42", "P43355", "P43361"]
    seq_pool = [prot_id for prot_id in ref_sequences if prot_id in proteome]

    others = [prot for prot in proteome if prot not in seq_pool]
    seq_pool += rd.Random(42).sample(others, k=min(n_randos, len(others)))

    kmers = {
        prot_id: kmer_set(proteome[prot_id], k)
        for prot_id in seq_pool
    }

    return {
        (a, b): exact_jaccard(kmers[a], kmers[b])
        for a, b in it.combinations(seq_pool, 2)
    }


def main() -> int:
    parser = ap.ArgumentParser()
    parser.add_argument("--fasta", type=pl.Path, default=pl.Path("data/human_proteome_reviewed.fasta"))
    parser.add_argument("--k", type=int, default=4)
    parser.add_argument("--saturation", action="store_true")
    args = parser.parse_args()

    if not args.fasta.exists():
        print(f"ERROR: FASTA file not located at {args.fasta}. Run download_proteome.py first.")
        return 1
    records, _ = load_fasta(args.fasta)
    proteome = {acc: rec.sequence for acc, rec in records.items()}

    if args.saturation:
        kmer_saturation(list(proteome.values()), max_k=6)

    correct_pep_pairs(proteome, k=args.k)
    ref = reference_build(proteome, k=args.k)
    print(f"Built {len(ref):,} floor reference pairs (k={args.k}).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
