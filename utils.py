from Bio import Align
valid_bases = {'A', 'T', 'G', 'C','N', 'R', 'Y', 'S','W', 'K', 'M','B', 'D', 'H', 'V'}

def validate_sequence(sequence, sequence_type):

    sequence = sequence.upper().strip()

    if sequence_type == "DNA":
        valid_characters = set("ATGCNRYSWKMBVDH")

    elif sequence_type == "RNA":
        valid_characters = set("AUGCNRYSWKMBVDH")

    elif sequence_type == "Protein":
        valid_characters = set("ACDEFGHIKLMNPQRSTVWY")

    else:
        return False

    for character in sequence:
        if character not in valid_characters:
            return False

    return True


def calculate_similarity(seq1, seq2):

    min_length = min(len(seq1), len(seq2))

    matches = 0

    for i in range(min_length):

        if seq1[i].upper() == seq2[i].upper():

            matches += 1

    similarity = (matches / min_length) * 100

    return similarity



def find_mutations(seq1, seq2):

    mutations = []

    min_length = min(len(seq1), len(seq2))

    for i in range(min_length):

        if seq1[i].upper() != seq2[i].upper():

            mutations.append((i + 1, seq1[i], seq2[i]))

    return mutations

def calculate_gc_content(sequence):

    sequence = sequence.upper()

    g_count = sequence.count("G")

    c_count = sequence.count("C")

    gc_content = ((g_count + c_count) / len(sequence)) * 100

    return gc_content

def align_sequences(seq1, seq2):

    aligner = Align.PairwiseAligner()

    alignment = aligner.align(seq1, seq2)

    return alignment[0]

