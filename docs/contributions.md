# Contributions

## Dalila
- Initial GitHub repository setup
- UniProt download script and FASTA parser (`src/data_loader.py`, `data/download_proteome.py`)
- Test subset of 50 sequences including MAGE-A proteins, titin, unrelated proteins, and synthetic test cases (`data/make_test_subset.py`)
- Dataset provenance records: UniProt release, dsownload date, sequence count, handling of duplicates and non-standard residues
- Data layer tests (`tests/test_data_loader.py`)
- Slide Presentation: Slides 2 and 3; Biological Motivation and Workflow 

## Mack
- K-mer extraction with base-20 integer encoding (`src/kmers.py`)
- Exact Jaccard and containment (`src/exact.py`)
- K-mer length and saturation analysis (`experiments/kmer_exp.py`)
- Reference similarity values used to evaluate MinHash and LSH
- Slide presentation: Slide 4; Representation 

## Aleyna
- MinHash signature generation with a shared seeded hash family (`src/minhash.py`)
- Accuracy experiment comparing MinHash estimates against exact Jaccard at 32, 64, and 128 hash functions (`experiments/minhash_exp.py`)
- Accuracy and error figures
- Dependency specification (`requirements.txt`)
- MinHash accuracy slide
- Presentation timed speaker notes
- Slide Presentation: Slides 5 and 6; MinHash theory and Results 

## Nisa
- LSH banding, bucket construction, and candidate retrieval (`src/lsh.py`)
- Retrieval experiment across four banding configurations, averaged over 20 hash seeds (`experiments/exp4_lsh_retrieval.py`)
- Recall and candidate-count evaluation against the exact baseline
- S-curve figure comparing observed retrieval against theory
- Manual subtitles additions to presentation video 
- Slide Presentation: Slides 7 and 8; LSH Theory and Results 

## Tracy
- Repository organization, folder structure, and shared function interfaces
- Project outline, research objectives, and planning document
- Presentation deck structure and slide drafts
- Demo notebook connecting all modules (`notebooks/demo.ipynb`)
- Biological case study and interpretation of MAGE-A family similarity and MAGE-A3/titin screening limitations
- Computational performance benchmarking, including exact Jaccard search, LSH retrieval, and candidate verification
- Time and space complexity analysis
- Algorithm test suite covering k-mers, exact similarity, MinHash, and LSH (`tests/test_algorithms.py`)
- Repository documentation: README, dataset notes, and reference list
- Clean environment verification and reproducibility checks
- Slide Presentation: Slides 9,10,11,12; Complexity, Implementation and Evaluation, Biological interpretation, and conclusion.   

## Shared
All members contributed to integration, troubleshooting, interpreting results, documentation, and presentation preparation.