"""
Download the reviewed human reference proteome FASTA file from UniProt & record provenance.

Usage:
    python data/download_proteome.py  # downloads to ./data/
    python data/download_proteome.py --outdir somewhere

Produces:
    <outdir>/human_proteome_reviewed.fasta
    <outdir>/dataset_provenance.json

The provenance file is the authoritative record for 3.1 section in notes.
Run script to confirm you are working with identical dataset across machines. 


"""

import argparse
import datetime
import hashlib
import json
import pathlib
import sys
import urllib.request


# -- dataset definition ---
# UP000005640 = Homo sapiens reference proteome
# reviewed:true = Swiss-Prot section only (manually curated)
# format=fasta = canonical sequence only. 

QUERY = "(proteome:UP000005640) AND (reviewed:true)"
STREAM_URL = (
    "https://rest.uniprot.org/uniprotkb/stream"
    "?query=%28proteome%3AUP000005640%29%20AND%20%28reviewed%3Atrue%29"
    "&format=fasta"
)

FASTA_NAME = "human_proteome_reviewed.fasta"
PROVENANCE_NAME = "dataset_provenance.json"

def download(url: str, dest: pathlib.Path) ->  dict:
    """Stream FASTA file to disk. Returns headers that carry provenance info"""
    print(f'Requesting {url}', file=sys.stderr)
    req = urllib.request.Request(url, headers={"User-Agent": "msse-micropresentation-project/1.0"})
    with urllib.request.urlopen(req) as resp, dest.open("wb") as out:
        headers = dict(resp.headers)
        download = 0
        while True:
            chunk = resp.read(1 << 16)
            if not chunk:
                break
            out.write(chunk)
            download += len(chunk)
            download += len(chunk)

            print(f'\r {downloaded / 1e6:.1f} MB', end="", file=sys.stderr)
        print(file=sys.stderr)
        return headers

def sha256_of(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def count_records(path: pathlib.Path) -> int:
    n = 0
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
    return n

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument()



