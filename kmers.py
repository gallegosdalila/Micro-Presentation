import pathlib as pl
from Step2_Jaccardian import Fasta_loder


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
        print(f"{k:>2} | {len(unique_kmers): > 14,} | {saturation:>92%}")

if __name__ == "__main__":
    proteome = Fasta_loder(pl.Path("data/human_ptoteome_reviewed.fasta"))
    kmer_saturation(list(proteome.values()))