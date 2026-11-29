from data_loader import AA_INDEX, ALPHABET_SIZE
 

# k-mer extraction 
def encode_kmer(kmer: str) -> int:
    """Base 20 integer, most significant residue comes first."""
    value = 0 
    for residue in kmer:
        value = value * ALPHABET_SIZE + AA_INDEX[residue]
    return value

def kmer_set(sequence: str, k:int) -> set[int]:
    """Unique encoded k-mers. k-mers with non-std residues are discarded. Get empty set 
    when we have a sequence shorter than k."""
    out = set()
    # store encoded integers instead of strings 
    for i in range(len(sequence) - k + 1): # sliding window of width k
        kmer = sequence[i:i + k]
        if all(residue in AA_INDEX for residue in kmer):
            out.add(encode_kmer(kmer))
    return out

