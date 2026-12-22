
"""Small tools for DNA sequences."""

def read_fasta(path):
    record, name = {}, None

    with open(path) as handle:
        for line in handle:
            line=line.strip()

            if line.startswith(">"):
                name = line[1:].split()[0]
                record[name] = ""
            elif line:
                record[name] +=line
    return record



def gc_content(seq):
    seq = seq.upper()
    known = len(seq) - seq.count("N")
    if known == 0:
        raise ValueError("Sequence has no A, T, C, G base")
    return ((seq.count("G")+seq.count("C"))/known)


def longest_orf(seq):
    seq = seq.upper()
    stop_codon=["TAA", "TAG", "TGA"]
    longest = ""

    for frame in range(3):
        frame_seq= seq[frame:]

        for start in range(0, len(frame_seq)-2,3):
             codon = frame_seq[start:start + 3]
             if codon=="ATG":
                for end in range(start + 3, len(frame_seq) - 2, 3):
                    stop = frame_seq[end:end + 3]
                    if stop in stop_codon:
                        candidate = frame_seq[start:end + 3]
                        if len(candidate) > len(longest):
                             longest = candidate
                        break
    return longest

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
def reverse_complement(seq):
    try:
        return "".join(COMPLEMENT[base] for base in reversed(seq.upper()))
    except KeyError as err:
        raise ValueError(f"not a DNA base: {err.args[0]!r}") from None
    