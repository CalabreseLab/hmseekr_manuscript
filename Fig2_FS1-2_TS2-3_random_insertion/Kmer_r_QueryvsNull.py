from hmseekr.kmers import kmers
import pandas as pd
from pathlib import Path
from scipy.stats import pearsonr


lncdict = kmers(fadir='./v47.lncRNA.can.500.nodup.OT1fixed.fa',kvec='6',
                 alphabet='ATCG',outputname='v47lncRNA',
                 outputdir='./k6counts/')


alldict = kmers(fadir='./v47_filtered_ot1fixed_unspliced.fa',kvec='6',
                 alphabet='ATCG',outputname='v47all',
                 outputdir='./k6counts/')


lnckmers = lncdict[6]
allkmers = alldict[6]

# Use a consistent order
ordered_kmers = sorted(allkmers.keys())

lncklist = [lnckmers[kmer] for kmer in ordered_kmers]
allklist = [allkmers[kmer] for kmer in ordered_kmers]   

r, p = pearsonr(lncklist, allklist)
# r = 0.8392929113364915
# p = 0.0


folder = Path("./fastaFiles")

results = []

for fa_file in sorted(folder.glob("*.fa")):
    temp = kmers(fadir=str(fa_file), kvec='6', alphabet='ATCG', outputname=fa_file.stem, outputdir='./k6counts/')
    qkmers = temp[6]

    # Build aligned count vectors
    qklist = [qkmers[kmer] for kmer in ordered_kmers]

    # Pearson correlation
    lncr, lncp = pearsonr(lncklist, qklist)
    allr, allp = pearsonr(allklist, qklist)

    results.append({"file": fa_file.stem, "lnc_r": lncr, "lnc_p": lncp, "all_r": allr, "all_p": allp})

df = pd.DataFrame(results)
df.to_csv("k6_query_lnc_all_r.csv", index=False)

