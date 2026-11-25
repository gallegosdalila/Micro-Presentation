
# create a dictionary keyed by accession
# parsing 
"""
FASTA loading, validation & history for the protein similarity.

This file checks for:
- how sequences are read off disk
- canonical 20-letter amino acid alphabet & its integer ordering
- what counts as non-standard residue
- how dups are detected & recorded 

Usage:

    from data_loader import load_fasta

    records, report = load_fasta("data/human_proteome_reviewed.fasta")
    print(report.summary())
    seq = records["P453357"].sequence (protein record)

"""

# compatibility import for Python versions
from __future__ import annotations

# following libraries help make our data easier to hold, describe & locate 
import collections # apply a behavior to dict list - specialized container types
import dataclasses # reduce amount of repetitive code holding no real info (boilerplate) 
import pathlib # object-oriented file system paths
import typing # vocab for describing what types your functions accept & return 

# --- Note: DO NOT RE-ORDER --- #
# The 20-integer encoding is alphabetical by one-letter code - conventional way

# alphabet ordering with A=0 to Y=19
STANDARD_AA: str = "ACDEFGHIKLMNPQRSTVWY" # skip UOBZJX - addressed below
AA_INDEX: dict[str, int] = {aa: i for i, aa in enumerate(STANDARD_AA)}
ALPHABET_SIZE: int = len(STANDARD_AA) # 20

# residues in Swiss-Prot outside of alphabet 
# U = selenocysteine, O = pyrrolysine, B/Z/J = ambiguidy , X = unknown 
# k-mers containing these are discarded while protein record mantained 
NON_STANDARD_AA: frozenset[str] = frozenset("UOBZJX")

@dataclasses.dataclass(frozen=True)
class ProteinRecord:
    """
    Protein Sequence & identifiers

    accession -- UniProt eg: "P43357"
    entry_name -- UniProt eg: "MAGA3_HUMAN"
    description -- from FASTA header
    sequence -- uppercase aa seq
    
    """

    accession: str
    entry_name: str
    description: str
    sequence: str

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def non_standard_residues(self) -> collections.Counter:
        """Counts residues not part of the alphabet in sequence"""
        return collections.Counter(c for c in self.sequence if c in NON_STANDARD_AA)

    @property
    def has_non_standard_residues(self) -> bool: 
        return any(c in NON_STANDARD_AA for c in self.sequence)

@dataclasses.dataclass
class LoadReport:
    """Information on the dataset"""

    source_path: str
    n_records: int = 0
    total_residues: int = 0
    min_length: int = 0
    max_length: int = 0
    longest_accession: str =""
    n_with_nonstandard: int = 0
    nonstandard_counts: collections.Counter = dataclasses.field(default_factory=collections.Counter)
    duplicate_groups: list[list[str]] = dataclasses.field(default_factory=list)
    

    @property
    def n_duplicate_records(self) -> int:
        """Records sharing sequence with another record"""
        return sum(len(g) for g in self.duplicate_groups)

    def summary(self) -> str:
        nonstd = ", ".join(
            f'{aa}={n:,}' for aa, n in sorted(self.nonstandard_counts.items())
        ) or 'none'
        return (
            f'Loaded {self.n_records:,} records from {self.source_path}\n'  # {expression : format instructions}
            f'  Total Residues        :  {self.total_residues:,}\n'
            f'  Length range          :  {self.min_length:,} - {self.max_length:,} AA'
            f'  (longest: {self.longest_accession})\n'
            f'  Records w/ non-std    : {self.n_with_nonstandard:,}\n'
            f'  Non-standard residues : {nonstd}\n'
            f'  Exact-duplicate seqs  : {len(self.duplicate_groups)} group(s), '
            f'{self.n_duplicate_records} records(s)'
        )

def parse_header(header: str) -> tuple[str, str, str]:
    """
        Reads the FASTA file line by line and converting it into one record per protein.
        -- accession, entry name, description, and full sequence --
        Keyed by accession for lookup by the rest of the pipeline.

        The result is one record per protein keyed by accession making it ready for k-mer generation (tokenization)

        reports dataset statistics as it loads: 
        - sequence count, length range, non-standard residue counts & exact duplicate sequences 
    """

    header = header.lstrip(">").strip() # remove loading & whitespace
    parts = header.split("|")

    if len(parts) >= 3:
        accession = parts[1]
        rest = parts[2]
        entry_name, _, description = rest.partition(" ")
    else:
        accession, _ , description = header.partition(" ")
        entry_name = accession 

    # strip trailing data 
    # use description so it reads cleanly in tables/figures
    for marker in (" OS=", " OX=", " GN=", " PE=", " SV="):
        idx = description.find(marker)
        if idx != -1:
            description = description[:idx]
    return accession, entry_name, description.strip()

def iter_fasta(path: str | pathlib.Path) -> typing.Iterator[ProteinRecord]:
    """
        Yield protein records from FASTA file one at a time.

        Streams rather than reading entire file so it is safe on full proteome. 
        handles both plain & gzip inout
    """

    path = pathlib.Path(path)
    if path.suffix == ".gz":
        import gzip
        fh = gzip.open(path, "rt", encoding="utf-8")
    else:
        fh = path.open("r", encoding="utf-8")

    with fh:
        header = None # current state of header
        chunks = []
        for line in fh:
            line = line.strip()

            if line.startswith(">"): # boundary marker 
                if header is not None: # check first ">" marker in the file 
                    accession, entry_name, description = parse_header(header)
                    yield ProteinRecord( 
                        accession=accession,
                        entry_name=entry_name,
                        description=description,
                        sequence="".join(chunks)
                    )
                header = line
                chunks = []
            else:
                chunks.append(line.upper()) # store sequence in uppercase

        if header is not None:
            accession, entry_name, description = parse_header(header)
            yield ProteinRecord(
                accession=accession,
                entry_name=entry_name,
                description=description,
                sequence="".join(chunks)
            )
def load_fasta(path: str | pathlib.Path):
    """Load FASTA file into an accession-keyed dict. Returns (records, report)"""
    path = pathlib.Path(path)
    records: dict[str, ProteinRecord] = {}
    report = LoadReport(str(path))
    by_sequence: dict[str, list[str]] = collections.defaultdict(list)

    for rec in iter_fasta(path):
        if rec.accession in records:
            raise ValueError(f'Duplicate accession {rec.accession!r} in {path}')
        records[rec.accession] = rec
        by_sequence[rec.sequence].append(rec.accession)

        report.n_records += 1
        report.total_residues += rec.length
        if rec.length > report.max_length:
            report.max_length = rec.length
            report.longest_accession = rec.accession
        if report.min_length == 0 or rec.length < report.min_length:
            report.min_length = rec.length
        nonstd = rec.non_standard_residues
        if nonstd: 
            report.n_with_nonstandard += 1
            report.nonstandard_counts.update(nonstd)

    report.duplicate_groups = sorted(
        sorted(accs) for accs in by_sequence.values() if len(accs) > 1
    )

    return records, report

# generate ground truth values for the test subset so you have something to check against 
# here are the expected k-mer counts & Jaccard values for the synthetic cases

# --- Reference Functions for cross-validation ---
# These functions are for checking production implementation agrees with 3.2 section notes

def reference_kmer_set(sequence: str, k: int):
    """All unique k-mers of sequence with all non-standard residues discarded"""
    out: set[str] = set()

    for i in range(len(sequence) - k + 1):
        kmer = sequence[i:i + k]
        if all(c in AA_INDEX for c in kmer):
            out.add(kmer)
    return out

def reference_encode(kmer: str):
    """Encode k-mer as a list of integers 0-19 with most significant bit first"""
    value = 0
    for c in kmer:
        value = value * ALPHABET_SIZE + AA_INDEX[c]
    return value

def reference_decode(value: int, k: int) -> str:
    """Decode integer back to k-mer string"""
    chars = []
    for _ in range(k):
        value, idx = divmod(value, ALPHABET_SIZE)
        chars.append(STANDARD_AA[idx])
    return "".join(reversed(chars))

def reference_jaccard(a: set, b: set) -> float:
    """Compute Jaccard similarity between two sets. Defined as 0.0 when both sets empty."""
    intersection = a & b
    union = a | b
    if not union:
        return 0.0
    return len(intersection) / len(union)


if __name__ == "__main__":
    import sys

    if len(sys.argv) != 2:
        print("Usage: python data_loader.py <fasta_file>")
        sys.exit(1)

    records, report = load_fasta(sys.argv[1])
    print(report.summary())