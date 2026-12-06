# References

## Clinical Studies

### Cameron et al. (2013)

**Paper:** Identification of a Titin-derived HLA-A1-presented peptide as a cross-reactive target for engineered MAGE A3-directed T cells  
**Journal:** Science Translational Medicine, 5(197), 197ra103  
**DOI:** https://doi.org/10.1126/scitranslmed.3006034  
**Full text:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6002776/

Identified a titin-derived peptide recognized by an affinity-enhanced MAGE-A3 T-cell receptor using amino acid scanning. Includes the two peptides for our correctness tests: MAGE-A3 (`EVDPIGHLY`) and titin (`ESDPIVAQY`), both HLA-A*01-restricted. Important ex of how exact k-mer matching can miss biologically relevant peptide similarities.

### Linette et al. (2013)

**Paper:** Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma  
**Journal:** Blood, 122(6), 863–871  
**DOI:** https://doi.org/10.1182/blood-2013-03-490565

Clinical report of fatal cardiac toxicity from the MAGE-A3 T-cell therapy trial. Autopsy findings showed myocardial damage and Tcell infiltration, with no evidence of MAGE-A3 expression in heart tissue. Background for the off target recognition problem.

### Morgan et al. (2013)

**Paper:** Cancer regression and neurologic toxicity following anti-MAGE-A3 TCR gene therapy  
**Journal:** Journal of Immunotherapy, 36(2), 133–151  
**DOI:** https://doi.org/10.1097/CJI.0b013e3182829903

Separate MAGE-A3 TCR trial reporting neurological toxicity linked to MAGE-A12 expression in the brain. Connects to the MAGE-A family similarity comparison.

** Note! Important distinction:** Different trial and TCR from Cameron/Linette, with HLA-A*02 rather than HLA-A*01 restriction and a different target peptide (`KVAELVHFL` vs. `EVDPIGHLY`). Whole-protein sequence similarity alone does not prove T-cell cross reactivity.

### Spear et al. (2019)

**Paper:** Understanding TCR affinity, antigen specificity, and cross-reactivity to improve TCR gene-modified T cells for cancer immunotherapy  
**Journal:** Cancer Immunology, Immunotherapy, 68(11), 1881–1889  
**DOI:** https://doi.org/10.1007/s00262-019-02401-0

Focussed research review on how TCR affinity shapes antigen specificity, and how affinity enhancement can produce on- and off-target cross-reactivity in engineered T-cell therapy. Figure 1 distinguishes on-target/on-tumor, on-target/off-tumor, and off-target recognition; adapted on slide 2. Notes that the MAGE-A3 titin cross-reactivity arose from affinity-enhancing CDR2 mutations rather than being missed by screening.

## Algorithms and Computational Methods

### Rajaraman, Leskovec & Ullman (2013)

**Book:** Mining of Massive Datasets  
**Chapter:** 3, Finding Similar Items  
**PDF:** https://www.lamsade.dauphine.fr/~litwin/cours98/Doc-cours-clouds/Ullman%20Mining%20Massive%20Data%20Sets.pdf  
**Official website:** https://www.mmds.org/

Chapter 3 covers Jaccard similarity, MinHash, and LSH banding. Main reference for how MinHash estimates Jaccard and how LSH identifies candidate matches using signature bands.

### Broder (1997)

**Paper:** On the Resemblance and Containment of Documents  
**Conference:** Compression and Complexity of Sequences  
**DOI:** https://doi.org/10.1109/SEQUEN.1997.666900

Paper on set resemblance and containment using sketch-based methods. Connects to our Jaccard and containment calculations, especially when comparing proteins with very different lengths.

### Ondov et al. (2016)

**Paper:** Mash: Fast Genome and Metagenome Distance Estimation Using MinHash  
**Journal:** Genome Biology, 17, 132  
**DOI:** https://doi.org/10.1186/s13059-016-0997-x

Discusses Mash, which uses MinHash for genomic similarity estimation. Helpful biological example of MinHash applied to sequence data, but our implementation focuses on proteins rather than genomes. We are not implementing Mash itself - found it context helpful. 

### Ondov et al. (2019)

**Paper:** Mash Screen: High-Throughput Sequence Containment Estimation for Genome Discovery  
**Journal:** Genome Biology, 20, 232  
**DOI:** https://doi.org/10.1186/s13059-019-1841-x

Dicusses Mash Screen, which estimates sequence containment using MinHash. Relevant to comparisons involving sequences of different lengths, where Jaccard can be low despite substantial shared sequence content. Our project focuses on calculating exact containment rather than implementing Mash Screen.

## Biological Dataset

### UniProt Human Reference Proteome

**Proteome ID:** UP000005640  
**Website:** https://www.uniprot.org/proteomes/UP000005640

Source of the reviewed human protein sequences for our analysis. Using Swiss-Prot canonical sequences gives us a consistent dataset without additional protein isoforms. Note: alternative isoforms won't be included.

**Dataset details:**

- UniProt release: 2026_04
- Download date: 2026-11-22
- Number of sequences: 20,414
- Canonical sequences only: yes, no alternative isoforms
- Filtering: k-mers containing residues outside the 20 standard amino acids are discarded; protein records are retained even when the resulting k-mer set is empty
- Duplicate handling: exact-duplicate sequences are detected and reported by `load_fasta`

Recorded in `data/dataset_provenance.json` with a SHA256 checksum of the downloaded FASTA.

## Related Work 

### Ma, Tromp & Li (2002)

**Paper:** PatternHunter: Faster and More Sensitive Homology Search  
**Journal:** Bioinformatics, 18(3), 440–445  
**DOI:** https://doi.org/10.1093/bioinformatics/18.3.440

Ma, Tromp, and Li introduced spaced seeds, which allow matching at specific positions instead of requiring a continuous match. This could help address one limitation of exact k-mer matching, where amino acid substitutions can break up otherwise similar sequences.

For example, the spaced-seed pattern 10111 matches positions 1, 3, 4, and 5 in the MAGE-A3 (EVDPI) and titin (ESDPI) peptide segments, even though the full peptides share no exact 4-mers.This shows how spaced seeds can identify similarities that exact contiguous k mers may miss.
