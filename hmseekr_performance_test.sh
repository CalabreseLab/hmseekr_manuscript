
###########################################################################################################################

# 0 is the stardard input, 1 is the standard output and 2 is the standard error
# 2>$1 means Send standard error (2) to the same destination as standard output (1)
# as /usr/bin/time -l writes its performance report to standard error, not standard output.
# 8642.57 real, real: total wall-clock runtime in seconds.
# 3363740672  maximum resident set size, peak process RSS, usually reported in bytes on macOS.
# the largest amount of physical RAM that your process occupied at any point while it was running

# kmer
/usr/bin/time -l hmseekr_kmers -fd './fastaFiles/XISTrB1.fa' -k 6 -a ATCG -name XrB1 -dir './counts/' 2>&1 | tee XrB_kmers_performance.txt
/usr/bin/time -l hmseekr_kmers -fd './fastaFiles/XISTint13.fa' -k 6 -a ATCG -name X13 -dir './counts/' 2>&1 | tee X13_kmers_performance.txt
/usr/bin/time -l hmseekr_kmers -fd './fastaFiles/NEAT1chk12.fa' -k 6 -a ATCG -name N12 -dir './counts/' 2>&1 | tee N12_kmers_performance.txt

/usr/bin/time -l hmseekr_kmers -fd './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -a ATCG -name v47lnc -dir './counts/' 2>&1 | tee null_kmers_performance.txt

# gridsearch
/usr/bin/time -l hmseekr_gridsearch -qf './fastaFiles/XISTrB1.fa' -nf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -pool './fastaFiles/v47_1000.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 25 -la 800 -name 'XISTrB1' -dir './gridsearch_XrB1/' -a 'ATCG' 2>&1 | tee XrB_gridsearch_performance.txt

/usr/bin/time -l hmseekr_gridsearch -qf './fastaFiles/XISTint13.fa' -nf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -pool './fastaFiles/v47_1000.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 200 -la 6000 -name 'XISTint13' -dir './gridsearch_X13/' -a 'ATCG' 2>&1 | tee X13_gridsearch_performance.txt

/usr/bin/time -l hmseekr_gridsearch -qf './fastaFiles/NEAT1chk12.fa' -nf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -pool './fastaFiles/v47_1000.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 200 -la 6000 -name 'NEAT1chk12' -dir './gridsearch_N12/' -a 'ATCG' 2>&1 | tee N12_gridsearch_performance.txt

# train

/usr/bin/time -l hmseekr_train -qd './counts/XrB1.dict' -nd './counts/v47lnc.dict' -k 6 -a ATCG -qT 0.9 -nT 0.93 -qPre XISTrB1 -nPre v47lnc -dir './markovModels/' 2>&1 | tee XrB_train_performance.txt

/usr/bin/time -l hmseekr_train -qd './counts/X13.dict' -nd './counts/v47lnc.dict' -k 6 -a ATCG -qT 0.99 -nT 0.9 -qPre XISTint13 -nPre v47lnc -dir './markovModels/' 2>&1 | tee X13_train_performance.txt

/usr/bin/time -l hmseekr_train -qd './counts/N12.dict' -nd './counts/v47lnc.dict' -k 6 -a ATCG -qT 0.99 -nT 0.9 -qPre NEAT1chk12 -nPre v47lnc -dir './markovModels/' 2>&1 | tee N12_train_performance.txt


# findhits_condE

/usr/bin/time -l hmseekr_findhits_condE -pool './fastaFiles/v47_1000.fa' -m './markovModels/XISTrB1_v47lnc/6/hmm.dict' -k 6 -name XISTrB1_v471k -dir './hits/' -a 'ATCG' -fa 2>&1 | tee XrB_findhits_performance.txt

/usr/bin/time -l hmseekr_findhits_condE -pool './fastaFiles/v47_1000.fa' -m './markovModels/XISTint13_v47lnc/6/hmm.dict' -k 6 -name XISTint13_v471k -dir './hits/' -a 'ATCG' -fa 2>&1 | tee X13_findhits_performance.txt

/usr/bin/time -l hmseekr_findhits_condE -pool './fastaFiles/v47_1000.fa' -m './markovModels/NEAT1chk12_v47lnc/6/hmm.dict' -k 6 -name NEAT1chk12_v471k -dir './hits/' -a 'ATCG' -fa 2>&1 | tee N12_findhits_performance.txt

# seekrpval

/usr/bin/time -l hmseekr_hitseekr -hd './hits/XISTrB1_v471k_6_viterbi.txt' -qf './fastaFiles/XISTrB1.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -li 0 -la 1000000 -pf 1.1 -rf -1.1 -dir './hits/' 2>&1 | tee XrB_pval_performance.txt

/usr/bin/time -l hmseekr_hitseekr -hd './hits/XISTint13_v471k_6_viterbi.txt' -qf './fastaFiles/XISTint13.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -li 0 -la 1000000 -pf 1.1 -rf -1.1 -dir './hits/' 2>&1 | tee X13_pval_performance.txt

/usr/bin/time -l hmseekr_hitseekr -hd './hits/NEAT1chk12_v471k_6_viterbi.txt' -qf './fastaFiles/NEAT1chk12.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -li 0 -la 1000000 -pf 1.1 -rf -1.1 -dir './hits/' 2>&1 | tee N12_pval_performance.txt

# seqstosummary

/usr/bin/time -l hmseekr_seqstosummary -qf './fastaFiles/XISTrB1.fa' -td './k6optimized_transit_XISTrB1.csv' -lf './lenfilter_XISTrB1.csv' -nf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -pool './fastaFiles/v47_1000.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -fc 'findhits_condE' -pf 0.05 -name 'XISTrB1' -dir './sts_XISTrB1/' -format wide -a 'ATCG' 2>&1 | tee XrB_seqstosummary_performance.txt

/usr/bin/time -l hmseekr_seqstosummary -qf './fastaFiles/XISTint13.fa' -td './k6optimized_transit_XISTint13.csv' -lf './lenfilter_XISTint13.csv' -nf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -pool './fastaFiles/v47_1000.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -fc 'findhits_condE' -pf 0.05 -name 'XISTint13' -dir './sts_XISTint13/' -format wide -a 'ATCG' 2>&1 | tee X13_seqstosummary_performance.txt

/usr/bin/time -l hmseekr_seqstosummary -qf './fastaFiles/NEAT1chk12.fa' -td './k6optimized_transit_NEAT1chk12.csv' -lf './lenfilter_NEAT1chk12.csv' -nf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -pool './fastaFiles/v47_1000.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -fc 'findhits_condE' -pf 0.05 -name 'NEAT1chk12' -dir './sts_NEAT1chk12/' -format wide -a 'ATCG' 2>&1 | tee N12_seqstosummary_performance.txt

/usr/bin/time -l hmseekr_seqstosummary -qf './fastaFiles/allquery.fa' -td './k6optimized_transit_allq.csv' -lf './lenfilter_allq.csv' -nf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -pool './fastaFiles/v47_1000.fa' -bkgf './fastaFiles/v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -fc 'findhits_condE' -pf 0.05 -name 'allquery' -dir './sts_allquery/' -format wide -a 'ATCG' 2>&1 | tee allq_seqstosummary_performance.txt

