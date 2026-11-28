
import math as mt
import pathlib as pl

from Step2_Jaccardian import Fasta_loder, extract_vector_20, exact_jaccard, containment_jaccard


def kmer_saturation(seqs: list[str], max_k: int = 10) -> None:
    print(f"{'k':>2} | {'Unique k-mers':>14} | {'Saturation':>10}")
    print("-" * 34)

    for k in range(1, max_k + 1):
        unique_kmers = {
            s[i : i +k]
            for s in seqs
            for i in range(len(s) - k + 1)
        }
        saturation = len(unique_kmers) / (20**k)
        print(f"{k:>2} | {len(unique_kmers): > 14,} | {saturation:>9.2%}")




def verify_magea3_titin(fasta_path: pl.Path) -> None:
    proteome = Fasta_loder(fasta_path)

    mage_sequence = "EVDPIGHLY"
    titin_sequence = "ESDPIVAQY"

    assert mage_sequence in proteome["P43357"], "EVDPIGHLY not found in Mage-A3 (P43357)"
    assert titin_sequence in proteome["Q8WZ42"], "ESDPIVAQY not found in Titin (Q8Wz42)"

    Jaccard_9mer = exact_jaccard(extract_vector_20(mage_sequence), extract_vector_20(titin_sequence))
    containment_9mer = containment_jaccard(extract_vector_20(mage_sequence), extract_vector_20(titin_sequence))

    assert mt.isclose(Jaccard_9mer, 6/12, rel_tol=1e-9), f"Expected o.5, got {Jaccard_9mer}"
    assert mt.isclose(containment_9mer, 6/9, rel_tol=1e-9), f"Expected 0.6667, got {containment_9mer}"

    jaccard_full = exact_jaccard(extract_vector_20(proteome["P43357"]), extract_vector_20(proteome["Q8WZ42"]))
    containment_full = containment_jaccard(extract_vector_20(proteome["P43357"]), extract_vector_20(proteome["Q8WZ42"]))

    print(f"[Pass] Clinical 9-mers -> Exact: {Jaccard_9mer:.4f} (6/12) | Containment: {containment_9mer:.4f} (6/9)")
    print(f"[Pass] Full Protien Sequence -> Exact: {jaccard_full:.4f}  | Containment: {containment_full:.4f}")

    