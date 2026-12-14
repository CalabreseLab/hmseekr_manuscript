from Bio import SeqIO
import pandas as pd
from pathlib import Path


def GCperct(fasta_file):
    total_gc = 0
    total_valid_bases = 0

    for record in SeqIO.parse(fasta_file, "fasta"):
        sequence = str(record.seq).upper()

        gc_count = sequence.count("G") + sequence.count("C")
        valid_base_count = (
            sequence.count("A")
            + sequence.count("T")
            + sequence.count("G")
            + sequence.count("C")
        )

        total_gc += gc_count
        total_valid_bases += valid_base_count

    if total_valid_bases > 0:
        combined_gc_percentage = (total_gc / total_valid_bases) * 100
        return f"{combined_gc_percentage:.2f}"
    else:
        return "No valid A, T, G, or C bases found."

GCperct('./v47.lncRNA.can.500.nodup.OT1fixed.fa')

GCperct('./v47_filtered_ot1fixed_unspliced.fa')


folder = Path("./fastaFiles")

results = []

for fa_file in sorted(folder.glob("*.fa")):
    gc_percentage = GCperct(fa_file)
    results.append({"file": fa_file.stem, "GC_percentage": gc_percentage})

df = pd.DataFrame(results)
df.to_csv("query_gc_percentages.csv", index=False)
