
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
    seq = records["P43357"]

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
    def has_nonstandard(self) -> bool: 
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
    n_with_nonstd: int = 0
    nonstd_counts: collections.Counter = dataclasses.field(default_factory=collections.Counter)
    duplicate_groups: list[list[str]] = dataclasses.field(default_factory=list)
    

    @property
    def n_duplicate_records(self) -> int:
        """Records sharing sequence with another record"""
        return sum(len(g) for g in self.duplicate_groups)

    def summary(self) -> str:
        nonstd = ", ".join(
            f'{aa}={n:,}' for aa, n in sorted(self.nonstd_counts.items())
        ) or 'none'
        return (
            f'Loaded {self.n_records:,} records from {self.source_path}\n'  # {expression : format instructions}
            f'  Total Residues        :  {self.total_residues:,}\n'
            f'  Length range          :  {self.min_length:,} - {self.max_length:,} AA'
            f'  (longest: {self.longest_accession})\n'
            f'  Records w/ non-std    : {self.n_with_nonstd:,}\n'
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

        



