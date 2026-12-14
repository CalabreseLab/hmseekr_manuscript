# calculate kmer and train markov model for XNM

from hmseekr.kmers import kmers
from hmseekr.train import train
from itertools import product
import os

# make folder
os.makedirs('./qtntcounts', exist_ok=True)
os.makedirs('./qtntmarkovModels', exist_ok=True)

xheaders = ['XISTrB1','XISTint13','NEAT1chk12']


xnmfiles = xheaders


nulldict = kmers(fadir='./v47.lncRNA.can.500.nodup.OT1fixed.fa',kvec='6',
                 alphabet='ATCG',outputname='v47TSC',
                 outputdir='./qtntcounts/')


print('finish null dict')

transition_values = [0.9, 0.93, 0.96, 0.99]

for xnm in xnmfiles:
    print(xnm)
    # count the kmers
    testdict = kmers(fadir=f'./fastaFiles/{xnm}.fa',kvec='6',
                     alphabet='ATCG',outputname=xnm,
                     outputdir='./qtntcounts/')
    
    # Loop through every qT/nT combination
    for currentqT, currentnT in product(transition_values, repeat=2):

        query_prefix = (
            f"{xnm}_qT{currentqT:g}_nT{currentnT:g}"
        )

        # train the model

        testmodel = train(querydir=f'./qtntcounts/{xnm}.dict', nulldir='./qtntcounts/v47TSC.dict',
                        kvec='6', alphabet='ATCG', queryT=currentqT, nullT=currentnT,
                        queryPrefix=query_prefix, nullPrefix='v47TSC', outputdir='./qtntmarkovModels/')
    
print('finish training')

