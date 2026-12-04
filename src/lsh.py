"""
LSH for MinHash signatures

Where this fits in the pipeline:
    k-mer sets (kmers.py) -> MinHash signatures (minhash.py) -> LSH candidates (this file) -> exact check (exact.py)

LSH Vocabulary:   
Signature: A protein's k-mer set that's been compressed into a fixed-length array of 128 MinHash values.
Band: A block of r consecutive values in a signature (1 chunk of the 128 values)
Bucket: The destination slot (in a hash table for that band) where hashed band values land

How it works:
LSH works by using signatures to quickly group likely similar items into buckets rather than comparing large sets or full vectors directly
    Cut each signature into b bands of r rows.  (b * r = 128 value signature).
    Every band has its own hash table. 
    A protein is stored in one bucket per band
    The bucket key is that band's r values
    To become candidates, 2 proteins must share a bucket (have an identical band) in at least one band

Why it works:
     Two signatures match at a position with probability J == their Jaccard similarity:
     When a pair becomes a candidate:       1 - (1 - J^r)^b

Cost/Trade-offs: 
      Longer signature dimensions (n) = Improve accuracy at higher compute/memory cost 
      More Rows Per Band (Larger `r`) = Stricter Matching, fewer candidates, but more similar proteins missed
      More Bands (Larger b) = Catches less similar pairs, so catches more, but takes more time since checks more candidates
LSH trades a little accuracy for lots of speed
"""



import numpy as np   # the signatures are made from NumPy integer arrays

# real hash values are always smaller than PRIME which means that an all-PRIME signature is an empty protein
from minhash import PRIME  # shared with minhash.py: a protein with no k-mers gets a signature filled with PRIME (PRIME = 2**31 - 1)


# Banded LSH index: one hash table per band, each mapping band values -> set of protein IDs
class LSHIndex:
    def __init__(self, num_bands: int, rows_per_band: int):
        self.b = num_bands  # number of bands the signature's cut into
        self.r = rows_per_band  # rows = signature values per band (b * r = 128)
        self.tables = [{} for _ in range(num_bands)] # creates a list w/ 1 empty dict (hash table) per band; each dict maps a band's values to the set of protein IDs w/ the same values 


    def _band_keys(self, signature: np.ndarray) -> list[bytes]:
        """Split a signature into b bands w/ each band's values become its bucket key"""
        if len(signature) != self.b * self.r:  # b * r must == signature length so that bands align
            raise ValueError(f"signature length {len(signature)} != {self.b} bands x {self.r} rows")
        bands = np.asarray(signature, dtype=np.int64).reshape(self.b, self.r)  # turn signature into int64 NumPy array and reshape 128 values w/ b rows (bands) and r columns (values)
        return [band.tobytes() for band in bands]  # return each band's r numbers as raw bytes to use as dict key (2 proteins w/ same band values get same key & end in same bucket)

    def add(self, seq_id: str, signature: np.ndarray) -> None:
        """Put a protein into one bucket per band's table"""
        if np.all(np.asarray(signature) == PRIME):  # if value == PRIME, then don't add protein to index since k-mers are invalid
            return
        # Pair each band's key w/ its hash table
        for table, key in zip(self.tables, self._band_keys(signature)):
            table.setdefault(key, set()).add(seq_id) # add protein's ID to its bucket

    def query(self, signature: np.ndarray) -> set[str]:
        """Every stored protein that shares at least one bucket (identical band) w/ its signature is returned"""
        if np.all(np.asarray(signature) == PRIME):
            return set()
        keys = self._band_keys(signature)
        # combines all the bands matching buckets
        return set().union(*(table.get(key, set()) for table, key in zip(self.tables, keys)))


def candidate_probability(j, b: int, r: int) -> np.ndarray:
    """Theoretical probability a pair with Jaccard similarity (j) becomes a candidate: 1 - (1 - j^r)^b"""
    return 1 - (1 - np.asarray(j, dtype=float) ** r) ** b  # Jaccard similarity: j^r = one band matches; (1 - j^r)^b = none match; 1 minus that = at least one matches



