# calculate kmer and train markov model for XNM

##################K6

from hmseekr.kmers import kmers
from hmseekr.train import train

import pandas as pd
import os

# make folder
os.makedirs('./newnullcounts', exist_ok=True)
os.makedirs('./newnullmarkovModels', exist_ok=True)

xheaders = ['XISTint1','XISTrA','XISTrF','XISTint2','XISTrB1','XISTint3','XISTrB2',
            'XISTint4','XISTint5','XISTrD','XISTint6','XISTint7','XISTint8','XISTint9',
            'XISTrE','XISTint10','XISTint11','XISTint12','XISTint13','XISTint14']
nheaders = [f'NEAT1chk{i}' for i in range(1, 23)]
mheaders = [f'MALAT1chk{i}' for i in range(1, 10)]


xnmfiles = xheaders + nheaders + mheaders


nulldict = kmers(fadir='./v47_filtered_ot1fixed_unspliced.fa',kvec='6',
                 alphabet='ATCG',outputname='v47TSC',
                 outputdir='./newnullcounts/')

# read in the optimized transition prob from optimized_transit_p_XNM.csv as a dataframe
transp=pd.read_csv('optimized_transit_p_allfunc_k6newnull.csv',header=0)


print('finish null dict')

for xnm in xnmfiles:
    print(xnm)
    # count the kmers
    testdict = kmers(fadir=f'./fastaFiles/{xnm}.fa',kvec='6',
                     alphabet='ATCG',outputname=xnm,
                     outputdir='./newnullcounts/')
    
    # get the transition prob for the model
    # locate the row index by matching transp col 'file' with xnm
    currentqT = transp.loc[transp['file'] == xnm, 'qT'].iloc[0]
    currentnT = transp.loc[transp['file'] == xnm, 'nT'].iloc[0]

    
    # train the model

    testmodel = train(querydir=f'./newnullcounts/{xnm}.dict', nulldir='./newnullcounts/v47TSC.dict',
                      kvec='6', alphabet='ATCG', queryT=currentqT, nullT=currentnT,
                      queryPrefix=xnm, nullPrefix='v47TSC', outputdir='./newnullmarkovModels/')
    
print('finish training')

