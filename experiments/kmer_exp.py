import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from data_loader import AA_INDEX, load_fasta
from exact import exact_jaccard, containment
from kmers import kmer_saturation

AA = set(AA_INDEX)



# Load sequences
loaded, reports = load_fasta("data/test_subset.fasta")
records = [(a, r.sequence) for a, r in loaded.items() if not a.startswith("SYN_")]

# Saturation across k = 2 to 6 (from kmers.py)
kmer_saturation([seq for _, seq in records], max_k=6)

# Length asymmetry: Exact Jaccard vs. Containment (k = 2 to 6)
print("\nk | Avg Jaccard | Avg Containment")
print("-" * 35)

for k in range(2, 7):
    # Extract valid 20-AA k-mers per sequence
    kmer_sets = {
        sid: {seq[i : i + k] for i in range(len(seq) - k + 1) if set(seq[i : i + k]) <= AA}
        for sid, seq in records
    }

    j_list, c_list = [], []
    for i in range(len(records)):
        for j in range(i + 1, len(records)):
            id1, id2 = records[i][0], records[j][0]
            # Put shorter sequence first for containment
            s1, s2 = (kmer_sets[id1], kmer_sets[id2]) if len(records[i][1]) <= len(records[j][1]) else (kmer_sets[id2], kmer_sets[id1])
            j_list.append(exact_jaccard(s1, s2))
            c_list.append(containment(s1, s2))

    print(f"{k} | {sum(j_list)/len(j_list):<11.4f} | {sum(c_list)/len(c_list):.4f}")








