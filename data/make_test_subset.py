"""
Build the ~50 sequence test subset from the full proteome set.

Usage:
    python data/make_test_subset.py
data/human_proteome_reviewed.fasta (must exist before running this script)
    python data/make_test_subset.py --fasta PATH
Produces:
    data/test_subset.fasta
    data/test_subset_expected.json (ground truth values for synthetic cases)

Subset is built deterministically from full set
- no random seed, no sampling library, nothing drifts between machines

Composition:
    1. MAGE-A family proteins (section 4 items)
    2. Titin (saturation/scale stress case)
    3. Unrelated proteins (should be low Jaccard - sanity check)
    4. Deterministic fill (evenly spaced across sorted proteome)
    5. Synthetic records (hand constructable edge cases with known k-mer counts & Jaccard values)

"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from data_loader import (ProteinRecord, load_fasta, reference_kmer_set, reference_jaccard)

TARGET_SIZE = 50
LINE_WIDTH = 60

# --- required real proteins ---
# verified on load: get warning rather than crashing if one absent 

MAGE_A_FAMILY = {
    "P43355": "MAGE-A1",
    "P43356": "MAGE-A2",
    "P43357": "MAGE-A3",  
    "P43358": "MAGE-A4",
    "P43360": "MAGE-A6",
    "P43363": "MAGE-A10",
    "P43364": "MAGE-A11",
    "P43365": "MAGE-A12",
}

TITIN = {"Q8WZ42": "Titin",}
UNRELATED = {
    "P69905": "Hemoglobin subunit alpha",
    "P68871": "Hemoglobin subunit beta",
    "P02768": "Serum albumin",
    "P01308": "Insulin",
    "P04637": "Cellular tumor antigen p53",
    "P00533": "Epidermal growth factor receptor",
}

# -- synthetic edge cases --
# the following are NOT real proteins, instead they represent a behavior we want to test. 
# They are hand-constructed so we can compute expected k-mer counts and Jaccard values for cross-validation.
# It covers boundaries for k-mer formula "L - k + 1 positions"
# endpoints of Jaccard range [0,1] 
# Handling rules states in section 3 notes 

# Expected values are computed at build time by data_loader.reference_*
# NOT hardcoded, so they stay correct if k changes. 

SYNTHETIC: dict[str, tuple[str, str]] = {
    # accession: (description, sequence)
    "SYN_IDENT_A": ("identical pair member A - expect Jaccard 1.0 with SYN_IDENT_B",
                    "ACDEFGHIKLMNPQRSTVWY"),
    "SYN_IDENT_B": ("identical pair member B - expect Jaccard 1.0 with SYN_IDENT_A",
                    "ACDEFGHIKLMNPQRSTVWY"),
    "SYN_DISJOINT_A": ("poly-alanine - one unique k-mer; also tests deduplication",
                       "AAAAAAAAAAAA"),
    "SYN_DISJOINT_B": ("poly-cysteine - expect Jaccard 0.0 with SYN_DISJOINT_A",
                       "CCCCCCCCCCCC"),
    "SYN_TOO_SHORT": ("shorter than k - expect an empty k-mer set, record retained",
                      "ACD"),
    "SYN_EXACT_K": ("length exactly k - expect exactly one k-mer",
                    "ACDE"),
    "SYN_CONTAINED": ("fully contained in SYN_CONTAINER - containment 1.0, Jaccard < 1.0",
                      "ACDEFGHI"),
    "SYN_CONTAINER": ("contains SYN_CONTAINED plus extra - length asymmetry demo",
                      "ACDEFGHIKLMNPQRSTVWYACDEFGHI"),
    "SYN_NONSTD_U": ("selenocysteine U mid-sequence - k-mers spanning it are discarded",
                     "ACDEFGUHIKLMNPQR"),
    "SYN_NONSTD_X": ("unknown residue X mid-sequence - differs from SYN_NONSTD_U only "
                     "at the non-standard position",
                     "ACDEFGXHIKLMNPQR"),
}

SYNTHETIC_PAIRS = [
    ("SYN_IDENT_A", "SYN_IDENT_B"),
    ("SYN_DISJOINT_A", "SYN_DISJOINT_B"),
    ("SYN_CONTAINED", "SYN_CONTAINER"),
    ("SYN_IDENT_A", "SYN_TOO_SHORT"),
    ("SYN_NONSTD_U", "SYN_NONSTD_X"),
]

def wrap(seq: str, width: int = LINE_WIDTH) -> str:
    """Wrap sequence to line width"""
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))

def write_fasta(records: list[ProteinRecord], path: pathlib.Path) -> None:
    """Write records to FASTA file"""
    with path.open("w", encoding="utf-8") as fh:
        for rec in records:
            if rec.accession.startswith("SYN_"):
                header = f">syn|{rec.accession}|{rec.entry_name} {rec.description}"
            else:
                header = f">sp|{rec.accession}|{rec.entry_name} {rec.description}"
            fh.write(f"{header}\n")
            if rec.sequence:
                fh.write(f"{wrap(rec.sequence)}\n")
            else:
                fh.write("\n")  # empty sequence, just a newline

def deterministic_fill(
        available: list[ProteinRecord], n_target: int, exclude: set[str]
) -> list[str]:
    """Pick n_target accessions evenly spaced across the sorted accession list
    Even spacing over sorted accessions gives a spread across UniPort's 
    accession space rather than a run of adjacent entries without needed a random seed. 
    """

    pool = [a for a in sorted(available) if a not in exclude]

    if n_target <= 0 or not pool:
        return []
    if n_target >= len(pool):
        return pool
    step = len(pool) / n_target
    return [pool[int(i * step)] for i in range(n_target)]

def expected_build(synthetic: list[ProteinRecord], k: int) -> dict:
    """Ground-truth k-mer sizes and pairwise Jaccard for the synthetic cases"""
    by_acc = {r.accession: r for r in synthetic}
    pairs = {}

    for a,b in SYNTHETIC_PAIRS:
        ka = reference_kmer_set(by_acc[a].sequence, k)
        kb = reference_kmer_set(by_acc[b].sequence, k)
        pairs[f"{a}|{b}"] = {
            "jaccard": reference_jaccard(ka, kb),
            "intersection": len(ka & kb),
            "union": len(ka | kb),
            "containment_a_in_b": len(ka & kb) / len(ka) if ka else None,
            "containment_b_in_a": len(ka & kb) / len(kb) if kb else None,
        }

    return {
        "k": k,
        "kmer_set_sizes": {a: len(reference_kmer_set(r.sequence, k))
                           for a, r in by_acc.items()},
        "pairwise_exact_jaccard": pairs,
    }

def main() -> int:
    here = pathlib.Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", type=pathlib.Path,
                    default=here / "human_proteome_reviewed.fasta")
    ap.add_argument("-k", type=int, default=4)
    args = ap.parse_args()

    if not args.fasta.exists():
        print(f"ERROR: {args.fasta} not found. Run download_proteome.py first.",
              file=sys.stderr)
        return 1

    all_records, report = load_fasta(args.fasta)
    print(report.summary(), file=sys.stderr)

    required = {**MAGE_A_FAMILY, **TITIN, **UNRELATED} # the double ** unpacks a dict into another dict -- merges them
    chosen = [a for a in required if a in all_records]
    missing = [f"{a} ({name})" for a, name in required.items() if a not in all_records]

    if missing:
        print("WARNING: not in the download: " + ", ".join(missing), file=sys.stderr)

    n_fill = TARGET_SIZE - len(chosen) - len(SYNTHETIC)
    chosen += deterministic_fill(list(all_records), n_fill, exclude=set(chosen))


    synthetic = [ProteinRecord(a, a, d, s) for a, (d,s) in SYNTHETIC.items()] # build list of proteinRecord from the SYNTHETIC dict
    subset = sorted((all_records[a] for a in chosen),                         # 3 things happening at once, data shape, unpacking, construction 
                    key=lambda r: r.accession) + synthetic

    write_fasta(subset, here / "test_subset.fasta")
    (here / "test_subset_expected.json").write_text(
        json.dumps(expected_build(synthetic, args.k), indent=2) + "\n",
        encoding="utf-8"
    )

    print(f"Wrote test_subset.fasta ({len(subset)} records: "
          f"{len(subset) - len(synthetic)} real + {len(synthetic)} synthetic) "
          f"and test_subset_expected.json at k={args.k}") 
    return 1 if missing else 0

if __name__ == "__main__":
    raise SystemExit(main())



    