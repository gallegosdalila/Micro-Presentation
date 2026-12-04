"""
Experiment 4: LSH retrieval performance

Run from the repo root:  python experiments/exp4_lsh_retrieval.py

Purpose of this is to see how well LSH finds similar proteins and how many proteins its returns.
In the experiments the LSH's answers will be checked against an answer key w/ exact Jaccard. 
It then compares what LSH actually did with the S-curve formula. 

We test four ways of splitting the 128-value signature (bands x rows) to see how loose vs strict banding changes what LSH finds
Our data:
    - 40 protein test sequences in data/test_subset.fasta with 10 synthetic cases (total 50 test)
    - MinHash is random, so all of the results are averaged over 20 hash seeds (274-293).
We measure:
  - recall: In order to know how many similar proteins it catches and misses we look at the fraction of true matches (pairs with exact Jaccard >= 0.3 from exact.py) LSH returns.
  - candidates per query: how many proteins LSH returns for each protein (vs 39 if we compared every protein against every other one) tells us how much work it saves (efficiency)
  - theory: the recall predicted by 1 - (1 - J^r)^b, to makes sure that what we observed is what was expected.


Output: a printed table and results/figures/exp4_scurve.png
""" 
############################Imports and Paths######################################
import itertools  # combinations() lists every pair of proteins once
import pathlib    # file paths that work on any operating system
import sys        # lets us add src/ to the import path

import matplotlib.pyplot as plt  # plotting
import numpy as np  # arrays and vectorized math

REPO = pathlib.Path(__file__).resolve().parents[1]  # repo root = one folder above experiments/
sys.path.insert(0, str(REPO / "src"))  # so the team modules (lsh, minhash, ...) can be imported by name

from data_loader import load_fasta  # reads a FASTA file into {accession: protein record}
from exact import exact_jaccard  # exact Jaccard = the ground truth LSH is judged against
from kmers import kmer_set  # protein sequence -> set of encoded k-mers
from lsh import LSHIndex, candidate_probability  # our banding index and the S-curve formula
from minhash import DEFAULT_NUM_HASHES, DEFAULT_SEED, minhash_signature # shared MinHash settings

########################### Settings ############################
K, SEEDS, THRESHOLD = 5, 20, 0.3 
CONFIGS = [(128, 1), (64, 2), (32, 4), (16, 8)]  # 4 diff configs for testing which is best: (bands, rows per band)
COLORS = ["C0", "C1", "C2", "C3"]

################ Data and Exact Baseline (no LSH used) ###################
# Important since we'll be using this as an answer key when comparing LSH w/ different configs
records, _ = load_fasta(REPO / "data" / "test_subset.fasta")  # testing data
ids = [a for a in records if not a.startswith("SYN_")]  # 40 real proteins
kmers = {a: kmer_set(records[a].sequence, K) for a in ids}
pairs = list(itertools.combinations(ids, 2))  # all 780 protein pairs, each listed once
exact = np.array([exact_jaccard(kmers[a], kmers[b]) for a, b in pairs])  # find the exact Jaccard for each of the 780 protein pairs
true_match = exact >= THRESHOLD  # ANSWER KEY CREATED: exact Jaccard determines which pairs are true matches (so these are the pairs that should be found)

#################### Make LSH Signatures ######################
#For each of the 20 seeds, every protein gets a 128 vlue MinHash signature. For accurate signature comparision, each seeds uses the same hash function
sigs_by_seed = [{a: minhash_signature(kmers[a], DEFAULT_NUM_HASHES, s) for a in ids}
                for s in range(DEFAULT_SEED, DEFAULT_SEED + SEEDS)]  # one {ID: signature} dict per seed

###################### Run LSH Once #######################
# Build one LSH index from one seed's signatures and return True/False for each pair based on whether LSH returned it
def found_pairs(sigs, b, r):
    index = LSHIndex(b, r)
    for a in ids:  # all proteins into buckets
        index.add(a, sigs[a])  # store protein a in one bucket per band
    cands = {a: index.query(sigs[a]) for a in ids}  # ask the index for each protein's candidates
    return np.array([y in cands[x] for x, y in pairs])  # checks if we found a pair

####################### Run Every Test and Repeat for Every Setting and Seed ###############################
found = np.array([[found_pairs(sigs, b, r) for sigs in sigs_by_seed] for b, r in CONFIGS])  # True/False array shaped (setting, seed, pair)
rate = found.mean(axis=1)  # what fraction of the 20 seeds when LSH found that pair

##################### Score w/ the Results Table ##############################
print(f"{true_match.sum()} true matches (J >= {THRESHOLD}) among {len(ids)} proteins\n")  # how many pairs LSH should find
print("\n".join(
    f"{b:>3} bands x {r} rows:  recall {f[:, true_match].mean():.2f} "  # the fraction of true matches that LSH found (from the 20 seeds averaged)
    f"(theory {candidate_probability(exact[true_match], b, r).mean():.2f}),  "  # what the S-curve predicts for those same pairs
    f"candidates/query {2 * f.sum(axis=1).mean() / len(ids):.1f} of {len(ids) - 1}" # how many proteins LSH returns per protein
    for (b, r), f in zip(CONFIGS, found)))

####################### figure: Plot Theory vs What LSH Actually Did ##########################
j = np.linspace(0, 1, 200)  # Jaccard values from 0 to 1 for drawing smooth curves
[plt.plot(j, candidate_probability(j, b, r), color=c, label=f"{b} bands x {r} rows") for (b, r), c in zip(CONFIGS, COLORS)]
[plt.scatter(exact, rt, s=10, color=c) for rt, c in zip(rate, COLORS)]
plt.axvline(exact[pairs.index(("P43357", "P43365"))], color="gray", ls=":")
plt.xlabel(f"Exact Jaccard similarity (k = {K})")  # x axis: how similar the pair really is
plt.ylabel("P(pair becomes a candidate)")  # y axis: chance LSH returns the pair
plt.title("LSH: theory (lines) vs observed (dots)")
plt.legend()
(REPO / "results" / "figures").mkdir(parents=True, exist_ok=True)
plt.savefig(REPO / "results" / "figures" / "exp4_scurve.png", dpi=200, bbox_inches="tight")
print("\nSaved results/figures/exp4_scurve.png")

