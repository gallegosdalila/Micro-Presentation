import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))


from exact import exact_jaccard, containment
from kmers import kmer_set
from data_loader import ALPHABET_SIZE, load_fasta

# Load sequences
loaded, report = load_fasta("data/test_subset.fasta")
print(report.summary())

records = [(a, r) for a,r in loaded.items() if not a.startswith("SYN_")]
print(f"\n{len(records)} real proteins")



# Length asymmetry: Exact Jaccard vs. Containment (k = 2 to 6)
print("\nk |   possible |     unique | saturation")
print("-" * 44)

for k in range(2, 7):
    # Extract valid 20-AA k-mers per sequence
    pooled = set()
    for _, rec in records:
        pooled |= kmer_set(rec.sequence, k)
    possible = ALPHABET_SIZE ** k 
    print(f"{k:>2}  |  {possible:>14,}  |  {len(pooled):>8,}  |  {len(pooled)/possible:>9.1%}")

print("\nk | Avg Jaccard | Avg Containment")
print("-" * 35)

for k in range(2, 7):
    sets = {a: kmer_set(rec.sequence, k) for a, rec in records}
    j_list, c_list = [], []
    for i in range(len(records)):
        for j in range(i + 1, len(records)):
            (id1, rec1), (id2, rec2) = records[i], records[j]
            # Put shorter sequence first for containment
            s1, s2 = ((sets[id1], sets[id2]) if rec1.length <= rec2.length
                      else (sets[id2], sets[id1]))
            j_list.append(exact_jaccard(s1, s2))
            c_list.append(containment(s1, s2))
    
    print(f"{k} | {sum(j_list)/len(j_list):<11.4f} | {sum(c_list)/len(c_list):.4f}")