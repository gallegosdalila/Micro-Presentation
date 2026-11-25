"""
Build the ~50 sequence test subset from the full proteome set.

Usage:
    python data/make_test_subset.py
data/human_proteome_reviewed.fasta (must exist before running this script)
    python data/make_test_subset.py --fasta PATH --out data/test_subset.fasta
Produces:
    data/test_subset.fasta
    data/test_subset_provenance.json (ground truth values for synthetic cases)

Subset is built deterministically from full set
- no random seed, no sampling library, nothing drifts between machines

Composition:
    1. MAGE-A family proteins (section 4 items)
    2. Titin ( saturation/scale stress case)
    3. Unrelated proteins (should be low Jaccard - sanity check)
    4. 

"""