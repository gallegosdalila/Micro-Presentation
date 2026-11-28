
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


    vec_mage = extract_vector_20(mage_sequence)
    vec_titin = extract_vector_20(titin_sequence)


