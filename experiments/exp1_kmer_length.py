# verification work for k-mers
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from data_loader import load_fasta
from kmers import kmer_set
from exact import exact_jaccard, containment 