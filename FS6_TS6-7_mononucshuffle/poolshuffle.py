# shuffle the input multiseq fasta file with the global ATGC count remained the same
# for each transcript, keep its length and coordinates
# but its ATGC frequencies are the same as global ATGC frequencies, not itself

import random
import sys

def read_fasta(path):
    records =[]
    name = None
    sequence =[]

    with open(path) as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if name is not None:
                    records.append((name, ''.join(sequence)))
                name = line
                sequence = []
            else:
                sequence.append(line)

    if name is not None:
        records.append((name, ''.join(sequence)))

    return records

def write_fasta(records, path, width=80):
    with open(path, 'w') as f:
        for name, sequence in records:
            f.write(f"{name}\n")
            for i in range(0, len(sequence), width):
                f.write(f"{sequence[i:i+width]}\n")

input_fasta = sys.argv[1]
output_fasta = sys.argv[2]
seed = int(sys.argv[3]) if len(sys.argv) > 3 else None

records = read_fasta(input_fasta)

if seed is not None:
    random.seed(seed)

lengths = [len(sequence) for _, sequence in records]
combined = ''.join(sequence.upper() for _, sequence in records)

shuffled_combined = list(combined)
random.shuffle(shuffled_combined)
shuffled_combined = ''.join(shuffled_combined)

output_records =[]
start = 0

for (name,_), length in zip(records, lengths):
    end = start + length
    shuffled_sequence = shuffled_combined[start:end]
    output_records.append((name, shuffled_sequence))
    start = end

write_fasta(output_records, output_fasta)