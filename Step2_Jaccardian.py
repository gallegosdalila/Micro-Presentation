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
    return