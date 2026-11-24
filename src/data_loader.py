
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

# --- Note: DO NOT ORDER --- #

