# randomly insert query to a transcript in pool and findhits to test recovery

import pandas as pd
import numpy as np
import random
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import tempfile
import shutil
import matplotlib.pyplot as plt
from typing import Optional, Tuple

from seekr.kmer_counts import BasicCounter as seekrBasicCounter 
from seekr.pearson import pearson as seekrPearson
from seekr.find_pval import find_pval
from seekr.find_dist import find_dist

from hmseekr.findhits_condE import findhits_condE
from itertools import product
from pathlib import Path

transition_values = [0.9, 0.93, 0.96, 0.99]
mutrate = 0.2
klen = 6

# fix random seed for reproducibility
seed = 42
rng=np.random.default_rng(seed)
my_rng=random.Random(seed)


def insertion_overlap_stats(
    real_start: int,
    real_len: int,
    guesses: pd.DataFrame
) -> Tuple[int, Optional[int], Optional[int], float, float]:
    """
    Compute overlap statistics between a true insertion and guessed fragments.

    Assumptions
    -----------
    - real_start is Python 0-based inclusive.
    - real_len is the length of the true insertion.
    - guesses has 1-based inclusive columns: 'Start' and 'End'.
    - guess fragments are non-overlapping and non-adjacent.

    Returns
    -------
    tuple:
        fragcount : int
            Number of guess fragments overlapping the real insertion.

        startdiff : int or None
            Difference between the real start and the first overlapping
            fragment start.

            startdiff = real_start_1based - first_fragment_start

            Positive means the first fragment starts before the real start.
            Negative means the first fragment starts after the real start.

        enddiff : int or None
            Difference between the last overlapping fragment end and the
            real end.

            enddiff = last_fragment_end - real_end_1based

            Positive means the last fragment ends after the real end.
            Negative means the last fragment ends before the real end.

        overlapperct : float
            Percent of the real insertion covered by overlapping guesses.

        interovunion : float
            Intersection over union between the real insertion and the
            overlapping guess fragments combined.
    """

    if real_len <= 0:
        raise ValueError("real_len must be > 0")

    if guesses.empty:
        return 0, None, None, 0.0, 0.0

    # Convert real insertion to 1-based inclusive coordinates
    real_start = real_start + 1
    real_end = real_start + real_len - 1

    # Find fragments that overlap the real insertion
    overlapping = guesses[
        (guesses["End"] >= real_start) &
        (guesses["Start"] <= real_end)
    ].copy()

    if overlapping.empty:
        return 0, None, None, 0.0, 0.0

    # Sort overlapping fragments
    overlapping = overlapping.sort_values(["Start", "End"]).reset_index(drop=True)

    fragcount = len(overlapping)

    firststart = int(overlapping.iloc[0]["Start"])
    lastend = int(overlapping.iloc[-1]["End"])

    # New returned values
    startdiff = real_start - firststart
    enddiff = lastend - real_end

    intersection_bp = 0
    guess_bp = 0

    for _, row in overlapping.iterrows():
        gs = int(row["Start"])
        ge = int(row["End"])

        # Length of this guess fragment
        guess_bp += ge - gs + 1

        # Intersection with real insertion
        ov_start = max(real_start, gs)
        ov_end = min(real_end, ge)

        if ov_end >= ov_start:
            intersection_bp += ov_end - ov_start + 1

    overlapperct = (intersection_bp / real_len) * 100

    # Since guess fragments do not overlap each other:
    # union = real insertion length + total guess length - intersection
    union_bp = real_len + guess_bp - intersection_bp

    interovunion = intersection_bp / union_bp if union_bp > 0 else 0.0

    return fragcount, startdiff, enddiff, overlapperct, interovunion


# Read all sequences into a list
pool=list(SeqIO.parse('../../v47_filtered_ot1fixed_combined.fa', "fasta")) # 6663

# read in lengthfilter
lenfilter=pd.read_csv('lengthfilter_XNM.csv', sep=',')

# load in the background sequences and calculate the seekr norm vectors
print('Calculating background norm vectors')
print('This could take a while if the background fasta file is large')
bkg_norm = seekrBasicCounter('../../v47.lncRNA.can.500.nodup.OT1fixed.fa', k=klen, log2='Log2.post', silent=True) 
bkg_norm.get_counts() 

mean_path = f'./bkg_mean_norm_{klen}mers.npy' 
std_path = f'./bkg_std_norm_{klen}mers.npy' 
np.save(mean_path, bkg_norm.mean)
np.save(std_path, bkg_norm.std)
print('Background norm vectors saved')

# find the dist of background
fitres = find_dist(inputseq='../../v47.lncRNA.can.500.nodup.OT1fixed.fa', k_mer=klen, models='common10', 
                    subsetting=True, subset_size = 10000, 
                    fit_model=True, statsmethod='ks',progress_bar=False, 
                    plotfit='modelfitplot', outputname='fitres')
plt.close('all')
# delete the intermediate files generated by find_dist
os.remove(f'bkg_mean_{klen}mers.npy')
os.remove(f'bkg_std_{klen}mers.npy')

# Module-level LUTs (build once)
_LUT_TO = np.full(256, -1, dtype=np.int8)
for b, i in [(ord('A'),0), (ord('T'),1), (ord('G'),2), (ord('C'),3)]:
    _LUT_TO[b] = i
_INV = np.frombuffer(b"ATGC", dtype=np.uint8)

def mutate_dna_numpy(seq: str, frac: float, rng=None) -> str:

    if rng is None: 
        rng = np.random.default_rng()
        
    s = np.frombuffer(seq.encode("ascii"), dtype=np.uint8).copy()
    n = s.size
    mk = max(1, int(round(n * frac)))
    idxs = rng.choice(n, size=mk, replace=False)

    cur = _LUT_TO[s[idxs]]            # 0..3
    r = rng.integers(0, 3, size=mk)    # 0,1,2
    new_idx = (cur + 1 + r) & 3       # one of the other 3 bases
    s[idxs] = _INV[new_idx]

    return s.tobytes().decode("ascii")




for record in SeqIO.parse('qtnt_seqs.fa', 'fasta'):
    name = record.id 
    seq  = str(record.seq)

    # save this seq into a fasta file
    with open('query.fa', 'w') as f:
        SeqIO.write(record, f, 'fasta')
    

    if name in lenfilter["query"].values:
        lmin = lenfilter.loc[lenfilter["query"] == name, "lenmin"].iloc[0]
        lmax = lenfilter.loc[lenfilter["query"] == name, "lenmax"].iloc[0]
    else:
        lmin = 200
        lmax = 6000
    
    print(name,flush=True)
    
    # assemble model dir

    for currentqT, currentnT in product(
        transition_values,
        repeat=2
    ):
        # Must match the queryPrefix used when training
        mname = f"{name}_qT{currentqT:g}_nT{currentnT:g}"

        # Construct the model directory
        modeldir =f"../../qtntmarkovModels/{mname}_v47TSC/{klen}/hmm.dict"

        results = []
        # repeat 1000 times
        for rep in range(1000):
            
            if rep % 100 == 0:
                print(f"At rep {rep}",flush=True)

        
            # random select a seq in pool
            pool_rec = my_rng.choice(pool)
            pool_seq = str(pool_rec.seq)

            # choose an insertion point
            insert_pos = my_rng.randint(0, len(pool_seq))

            # check if mutation is needed
            if mutrate == 0.0:
                # no mutation
                new_seq = pool_seq[:insert_pos] + seq + pool_seq[insert_pos:]
            else:
                # mutate 
                mutated_query = mutate_dna_numpy(seq, frac=mutrate, rng=rng)
                # insert the query into the seq
                new_seq = pool_seq[:insert_pos] + mutated_query + pool_seq[insert_pos:]


            new_rec = SeqRecord(Seq(new_seq),id=pool_rec.id)

            # write it out to a uniquely named temp file
            with tempfile.NamedTemporaryFile(mode='w+', suffix='.fa', delete=False) as tmp:
                SeqIO.write(
                    SeqRecord(Seq(new_seq),
                            id=record.id),
                    tmp, 'fasta'
                )
                tmp_path = tmp.name

            testhits = findhits_condE(searchpool=tmp_path,
                                    modeldir=modeldir,
                                    knum=klen,outputname='hits',outputdir='./intermediates_hits/',
                                    alphabet='ATCG',fasta=True,progressbar=False)

            # only keep the rows in hits if Length col is greater than lengthfilter
            testhits = testhits[testhits['Length']>lmin]
            testhits = testhits[testhits['Length']<lmax]

            # check if there are any hits left after filtering
            # if not, return an empty dataframe and print warning
            if testhits.shape[0] == 0:
                print('No hits left after length filtering')
                print('Please adjust the length filter lenmin and lenmax')
                print('No file is saved')
                # stash your metrics
                results.append({
                    'query_id':   name,
                    'pool_id':    pool_rec.id,
                    'insert_pos': insert_pos,
                    'ovhit_count': 0,
                    'ovhit_count_0.05': 0,
                    'ovhit_count_0.01': 0,
                    'ovhit_count_0.001': 0,
                    'start_diff': None,
                    'start_diff_0.05': None,
                    'start_diff_0.01': None,
                    'start_diff_0.001': None,
                    'end_diff': None,
                    'end_diff_0.05': None,
                    'end_diff_0.01': None,
                    'end_diff_0.001': None,
                    'recover_pert':   0.0,
                    'recover_pert_0.05':   0.0,
                    'recover_pert_0.01':   0.0,
                    'recover_pert_0.001':  0.0,
                    'interovunion': 0.0,
                    'interovunion_0.05': 0.0,
                    'interovunion_0.01': 0.0,
                    'interovunion_0.001': 0.0
                })
                
                os.remove(tmp_path)
                if os.path.exists(f'./hits_{klen}_viterbi.txt'):
                    os.remove(f'./hits_{klen}_viterbi.txt')
                # move on to the next rep
                continue

            # save the hits sequences
            hits_seq = testhits['Sequence']
            hits_header = testhits['seqName']+'_'+testhits['Start'].astype(str)+'_'+testhits['End'].astype(str)
            hitseqdir = './intermediates_hits/hits_seqs.fa'
            
            # save the hits sequences and its header to a fasta file
            with open(hitseqdir, 'w') as f:
                for i in range(len(hits_seq)):
                    f.write(f'{hits_header.iloc[i]}\n{hits_seq.iloc[i]}\n')

            # calculate r value
            query_count = seekrBasicCounter(infasta='query.fa', outfile='intermediates_hits/seekrquery_counts.csv', k=klen, mean=mean_path, std=std_path, log2='Log2.post', silent=True) 
            query_count.make_count_file()

            hits_count = seekrBasicCounter(infasta=hitseqdir, outfile='intermediates_hits/seekrhits_counts.csv', k=klen, mean=mean_path, std=std_path, log2='Log2.post', silent=True) 
            hits_count. make_count_file()

            sim = seekrPearson(hits_count.counts,query_count.counts)
            testhits['seekr_rval']=sim

            # find the p value of the seekr r score
            pvals=find_pval(seq1file=hitseqdir, seq2file='query.fa', 
                            mean_path=mean_path, std_path=std_path,
                            k_mer=klen, fitres=fitres, log2='Log2.post', 
                            bestfit=1, outputname=f'intermediates_hits/hits_seekr_pval', progress_bar=False)
            
            # change the first column name of pvals
            pvals.columns = ['seekr_pval']
            pvals = pvals.reset_index(drop=True)
            testhits = testhits.reset_index(drop=True)

            # add the pvals seekr_pval values to the hits dataframe as a new column seekr_pval
            testhits['seekr_pval'] = pvals['seekr_pval']

            # len of mutated_query is the same as len seq

            fragcount, startdiff, enddiff, overlapperct, interovunion = insertion_overlap_stats(insert_pos, len(seq), testhits)
            # filter by seekr_pval <0.05
            testhits005 = testhits[testhits['seekr_pval']<0.05]
            fragcount005, startdiff005, enddiff005, overlapperct005, interovunion005 = insertion_overlap_stats(insert_pos, len(seq), testhits005)
            # filter by seekr_pval <0.01
            testhits001 = testhits[testhits['seekr_pval']<0.01]
            fragcount001, startdiff001, enddiff001, overlapperct001, interovunion001 = insertion_overlap_stats(insert_pos, len(seq), testhits001)
            # filter by seekr_pval <0.001
            testhits0001 = testhits[testhits['seekr_pval']<0.001]
            fragcount0001, startdiff0001, enddiff0001, overlapperct0001, interovunion0001 = insertion_overlap_stats(insert_pos, len(seq), testhits0001)


            # clean up the temp file
            os.remove(tmp_path)
            if os.path.exists(f'./hits_{klen}_viterbi.txt'):
                os.remove(f'./hits_{klen}_viterbi.txt')


            if os.path.exists('./intermediates_hits'):
                shutil.rmtree('./intermediates_hits')

            # stash your metrics
            results.append({
                'query_id':   name,
                'pool_id':    pool_rec.id,
                'insert_pos': insert_pos,
                'ovhit_count': fragcount,
                'ovhit_count_0.05': fragcount005,
                'ovhit_count_0.01': fragcount001,
                'ovhit_count_0.001': fragcount0001,
                'start_diff': startdiff,
                'start_diff_0.05': startdiff005,
                'start_diff_0.01': startdiff001,
                'start_diff_0.001': startdiff0001,
                'end_diff': enddiff,
                'end_diff_0.05': enddiff005,
                'end_diff_0.01': enddiff001,
                'end_diff_0.001': enddiff0001,
                'recover_pert':   overlapperct,
                'recover_pert_0.05':   overlapperct005,
                'recover_pert_0.01':   overlapperct001,
                'recover_pert_0.001':  overlapperct0001,
                'interovunion': interovunion,
                'interovunion_0.05': interovunion005,
                'interovunion_0.01': interovunion001,
                'interovunion_0.001': interovunion0001
            })

        df = pd.DataFrame(results)
        df.to_csv(f'{mname}_recover_percentage.csv', index=False)


    # 4) once everything’s done, remove query.fa
    if os.path.exists('./query.fa'):
        os.remove('./query.fa')
    
