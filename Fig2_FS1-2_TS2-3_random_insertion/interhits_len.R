# calculate inter-hits length for multiple hits transcripts
# count single hit transcripts
# go into the folder that contain all the hits with seekr pval

library(dplyr)

hitfiles<-dir(pattern='.*_seekr.txt',full.names = F)

comb<-data.frame(query=rep(NA_character_,length(hitfiles)),
                 ttl_transcript=rep(NA_integer_,length(hitfiles)),
                 unihit_transcript=rep(NA_integer_,length(hitfiles)),
                 interhit_minlen=rep(NA_integer_,length(hitfiles)),
                 interhit_medianlen=rep(NA_real_,length(hitfiles)),
                 interhit_mean=rep(NA_real_,length(hitfiles)))

for (n in 1:length(hitfiles)) {
  print(n)
  fl<-hitfiles[n]
  temp<-read.table(fl,sep='\t',header=T)
  
  temp$Sequence<-NULL
  
  # filter to keep only p0.05
  temp<-temp[which(temp$seekr_pval<0.05),]
  
  comb$query[n]<-gsub('tsc_condE_newpool_unspliced_|_6_viterbi_seekr.txt','',fl)
  
  comb$ttl_transcript[n]<-length(unique(temp$seqName))
  
  unitemp<- temp %>%
    group_by(seqName) %>%
    filter(n()==1) %>%
    ungroup()
  
  duptemp<- temp %>%
    group_by(seqName) %>%
    filter(n()>1) %>%
    ungroup()
  
  comb$unihit_transcript[n]<-nrow(unitemp)
  
  
  duptemp <- duptemp %>%
    group_by(seqName) %>%
    arrange(Start, .by_group = TRUE) %>%
    mutate(interhit=lead(Start)-End) %>%
    ungroup()
  
  comb$interhit_minlen[n]<-min(duptemp$interhit,na.rm = T)
  comb$interhit_medianlen[n]<-median(duptemp$interhit,na.rm = T)
  comb$interhit_mean[n]<-mean(duptemp$interhit,na.rm=T)
  
}

write.csv(comb,'interhits_len.csv',row.names = F)
