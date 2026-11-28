import pathlib as pl
 
Amino_Acid_Alphabet = "ACDEFGHIKLMNPQRSTVWY"


def Fasta_loder(path: pl.Path) -> dict[str, str]:
    sequences = {}
    current_id = None
    chunks = []

    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    sequences[current_id] = "".join(chunks)

                current_id = line.split("|")[1]
                chunks = []
            else:
                chunks.append(line)

        if current_id is not None:
            sequences[current_id] = "".join(chunks)
    return sequences

def extract_vector_20(seq: str) -> tuple[int, ...]:
    return tuple(seq.count(aa) for aa in Amino_Acid_Alphabet)

def exact_jaccard(vec_a: tuple[int, ...], vec_b: tuple[int, ...]) -> float:

    intersection = sum(min(a, b) for a, b in zip(vec_a, vec_b))
    union = sum(max(a, b) for a, b in zip(vec_a, vec_b))

    return intersection / union if union > 0 else 1.0

def containment_jaccard(vec_a: tuple[int, ...], vec_b: tuple[int, ...]) -> float:

    intersection = sum(min(a, b) for a, b in zip(vec_a, vec_b))

    totes_a = sum(vec_a)

    return intersection / totes_a if totes_a > 0 else 0.0


def kmer_saturation(seqs: list[str], max_k: int = 10) -> None:
    


    