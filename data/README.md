# Data

Run `data/download_proteome.py` to download the reviewed human reference proteome from UniProt (UP000005640, Swiss-Prot, canonical sequences).

The full FASTA file is not included in the repository. The smaller `test_subset.fasta` file (~50 sequences) is included and contains MAGE-A family proteins, titin, unrelated proteins, and synthetic sequences for unit testing.

Record the following when downloading the data:
- UniProt release version: 2026_04
- Download date: 11/22/26
- Final sequence count: 20,414


# Notes
We chose the reviewed human reference proteome from UniProt (UP000005640), using Swiss-Prot canonical sequences because they're well annotated and provide a consistent dataset of around 20,000 proteins.

Using canonical sequences also avoids including multiple isoforms of the same protein, keeping the dataset manageable for testing MinHash and LSH. This makes it easier to focus on evaluating the algorithms, although excluding alternative isoforms means we won't capture every possible protein variation.