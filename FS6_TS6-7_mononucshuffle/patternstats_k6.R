

sname<-'s1'
sname<-'s2'
sname<-'s3'

#################################################
########## p0.05
setwd("/mononucshuffle")

library(Biostrings)
library(dplyr)
library(tidyr)


###################### process XIST files
# transcripts that contained a hit to Repeats A and F within its first 3kb
# followed by hits to both Repeats B1/2 
# followed by hits to D, followed by a hit to Repeat E. At p < 0.05


#### first get all transcripts that contain hits to all features
filelist05<-dir(path=paste0('./XIST_05_',sname,'/'),pattern='*._wide.csv')

for (n in 1:length(filelist05)) {
  
  temp<-read.csv(paste0('./XIST_05_',sname,'/',filelist05[n]),header=T)
  
  temp<-temp[,c("seqName","total_unique_coverage")]
  
  colnames(temp)[2]<-paste0(gsub('_wide.csv','',filelist05[n]),'_tuc0.05')
  
  if (exists('comb')) {
    # only keep transcripts that has hits in both dfs
    comb<-inner_join(comb, temp, by = "seqName")
  } else {
    comb<-temp
  }
}

write.csv(comb,paste0('transcripts_withallXISThits_p05_',sname,'.csv'),row.names = F)

sum(grepl('unspliced',comb$seqName)) 

### go through the raw file one by one and check the pattern

xra<-read.csv(paste0('./XIST_05_',sname,'/XISTrA_raw.csv'),header=T)

# keep the rows/transcripts in xra that exists in comb
xra<-semi_join(xra,comb,by='seqName')

# check length 
length(unique(xra$seqName))

# filter for rows that has start <=3000
xra<-xra[which(xra$Start<=3000),]

xra<-xra[,c(1,4)]

xra_collapsed <- xra %>%
  group_by(seqName) %>%
  summarise(
    Start   = min(Start,   na.rm = TRUE),
    .groups = "drop"
  )


xrf<-read.csv(paste0('./XIST_05_',sname,'/XISTrF_raw.csv'),header=T)

# keep the rows/transcripts in xrf and exists in xra_collapsed
xrf<-semi_join(xrf,xra_collapsed,by='seqName')

# check length 
length(unique(xrf$seqName))

# filter for rows that has start <=3000
xrf<-xrf[which(xrf$Start<=3000),]

xrf<-xrf[,c(1,4)]

xrf_collapsed <- xrf %>%
  group_by(seqName) %>%
  summarise(
    Start   = min(Start,   na.rm = TRUE),
    .groups = "drop"
  )


# get the max for xra and xrf start as the mark for B12
xraf <- xra_collapsed %>%
  inner_join(xrf_collapsed, by = "seqName", suffix = c(".1", ".2")) %>%
  transmute(
    seqName,
    Start = pmax(Start.1, Start.2, na.rm = TRUE)
  )


xrb12<-read.csv(paste0('./XIST_05_',sname,'/XISTrB12_raw.csv'),header=T)

# keep the rows/transcripts exist after filtering
xrb12<-semi_join(xrb12,xraf,by='seqName')
# check length
length(unique(xrb12$seqName))

# Check if xrb12 has at least one start > xraf$start (for that same name)
# If yes, then among xrb1 rows with start > xraf$start, pick the smallest such start
# Output name + that chosen start

xrb12_fl <- xrb12 %>%
  inner_join(xraf, by = "seqName", suffix = c(".B12", ".AF")) %>%
  filter(Start.B12 > Start.AF) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.B12, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.B12)



xrd<-read.csv(paste0('./XIST_05_',sname,'/XISTrD_raw.csv'),header=T)

# keep the rows/transcripts exist after filtering
xrd<-semi_join(xrd,xrb12_fl,by='seqName')
# check length 
length(unique(xrd$seqName))

xrd_fl <- xrd %>%
  inner_join(xrb12_fl, by = "seqName", suffix = c(".D", ".B12")) %>%
  filter(Start.D > Start.B12) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.D, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.D)


xre<-read.csv(paste0('./XIST_05_',sname,'/XISTrE_raw.csv'),header=T)

# keep the rows/transcripts exist after filtering
xre<-semi_join(xre,xrd_fl,by='seqName')
# check length 
length(unique(xre$seqName))

xre_fl <- xre %>%
  inner_join(xrd_fl, by = "seqName", suffix = c(".E", ".D")) %>%
  filter(Start.E > Start.D) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.E, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.E)


comb_fl<-semi_join(comb,xre_fl,by='seqName')

write.csv(comb_fl,paste0('XIST_pattern_matched_p05_',sname,'.csv'),row.names = F)


chromlist<-c(paste0('chr',c(1:22)),'chrX','chrY')

templist<-strsplit(comb_fl$seqName,'_',fixed=T)
tempchrom<-sapply(templist,'[[',2)
comb_fl<-comb_fl[tempchrom %in% chromlist,]
write.csv(comb_fl,paste0('XIST_pattern_matched_p05_',sname,'.csv'),row.names = F)

rm(comb)
rm(comb_fl)

###########################################################
####### p0.01
setwd("/mononucshuffle")

library(Biostrings)
library(dplyr)
library(tidyr)


###################### process XIST files
# transcripts that contained a hit to Repeats A and F within its first 3kb
# followed by hits to both Repeats B1/2 
# followed by hits to D, followed by a hit to Repeat E. At p < 0.05


#### first get all transcripts that contain hits to all features
filelist05<-dir(path=paste0('./XIST_01_',sname,'/'),pattern='*._wide.csv')

for (n in 1:length(filelist05)) {
  
  temp<-read.csv(paste0('./XIST_01_',sname,'/',filelist05[n]),header=T)
  
  temp<-temp[,c("seqName","total_unique_coverage")]
  
  colnames(temp)[2]<-paste0(gsub('_wide.csv','',filelist05[n]),'_tuc0.01')
  
  if (exists('comb')) {
    # only keep transcripts that has hits in both dfs
    comb<-inner_join(comb, temp, by = "seqName")
  } else {
    comb<-temp
  }
}

write.csv(comb,paste0('transcripts_withallXISThits_p01_',sname,'.csv'),row.names = F)
sum(grepl('unspliced',comb$seqName)) 

### go through the raw file one by one and check the pattern

xra<-read.csv(paste0('./XIST_01_',sname,'/XISTrA_raw.csv'),header=T)

# keep the rows/transcripts in xra that exists in comb
xra<-semi_join(xra,comb,by='seqName')

# check length 
length(unique(xra$seqName))

# filter for rows that has start <=3000
xra<-xra[which(xra$Start<=3000),]

xra<-xra[,c(1,4)]

xra_collapsed <- xra %>%
  group_by(seqName) %>%
  summarise(
    Start   = min(Start,   na.rm = TRUE),
    .groups = "drop"
  )

xrf<-read.csv(paste0('./XIST_01_',sname,'/XISTrF_raw.csv'),header=T)

# keep the rows/transcripts in xrf and exists in xra_collapsed
xrf<-semi_join(xrf,xra_collapsed,by='seqName')

# check length 
length(unique(xrf$seqName))

# filter for rows that has start <=3000
xrf<-xrf[which(xrf$Start<=3000),]

xrf<-xrf[,c(1,4)]

xrf_collapsed <- xrf %>%
  group_by(seqName) %>%
  summarise(
    Start   = min(Start,   na.rm = TRUE),
    .groups = "drop"
  )


# get the max for xra and xrf start as the mark for B12
xraf <- xra_collapsed %>%
  inner_join(xrf_collapsed, by = "seqName", suffix = c(".1", ".2")) %>%
  transmute(
    seqName,
    Start = pmax(Start.1, Start.2, na.rm = TRUE)
  )


xrb12<-read.csv(paste0('./XIST_01_',sname,'/XISTrB12_raw.csv'),header=T)

# keep the rows/transcripts exist after filtering
xrb12<-semi_join(xrb12,xraf,by='seqName')
# check length
length(unique(xrb12$seqName))

# Check if xrb12 has at least one start > xraf$start (for that same name)
# If yes, then among xrb1 rows with start > xraf$start, pick the smallest such start
# Output name + that chosen start

xrb12_fl <- xrb12 %>%
  inner_join(xraf, by = "seqName", suffix = c(".B12", ".AF")) %>%
  filter(Start.B12 > Start.AF) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.B12, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.B12)




xrd<-read.csv(paste0('./XIST_01_',sname,'/XISTrD_raw.csv'),header=T)

# keep the rows/transcripts exist after filtering
xrd<-semi_join(xrd,xrb12_fl,by='seqName')
# check length 
length(unique(xrd$seqName))

xrd_fl <- xrd %>%
  inner_join(xrb12_fl, by = "seqName", suffix = c(".D", ".B12")) %>%
  filter(Start.D > Start.B12) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.D, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.D)



xre<-read.csv(paste0('./XIST_01_',sname,'/XISTrE_raw.csv'),header=T)

# keep the rows/transcripts exist after filtering
xre<-semi_join(xre,xrd_fl,by='seqName')
# check length 
length(unique(xre$seqName))

xre_fl <- xre %>%
  inner_join(xrd_fl, by = "seqName", suffix = c(".E", ".D")) %>%
  filter(Start.E > Start.D) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.E, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.E)
# 0

comb_fl<-semi_join(comb,xre_fl,by='seqName')

write.csv(comb_fl,paste0('XIST_pattern_matched_p01_',sname,'.csv'),row.names = F)


chromlist<-c(paste0('chr',c(1:22)),'chrX','chrY')

templist<-strsplit(comb_fl$seqName,'_',fixed=T)
tempchrom<-sapply(templist,'[[',2)
comb_fl<-comb_fl[tempchrom %in% chromlist,]

write.csv(comb_fl,paste0('XIST_pattern_matched_p05_',sname,'.csv'),row.names = F)
rm(comb)
rm(comb_fl)

####################################
# add gene biotype to the matched transcripts

setwd("/mononucshuffle")

library(Biostrings) # needed to be loaded first, before rtracklayer
library(rtracklayer)
library(data.table) # better data handling
library(dplyr)

gtf_file<-'comprehensive_annotation_v47_unspliced_new_kcnq1ot1_1_22_25.gtf'

# extract info from gtf
gtf<-import(gtf_file)

# get the transcript id, gene id, strand, start and end coordinates for each exon
genes <- gtf[ mcols(gtf)$type == "gene" ]

genes <- as.data.table(genes)

add_gene_type<-function(filepath,genes) {
  
  df<-read.csv(filepath,header=T)
  
  temp<-strsplit(df$seqName,'_',fixed=T)
  
  tgeneid<-sapply(temp,'[[',6)
  
  df$gene_type<-''
  
  for (n in 1:length(tgeneid)) {
    
    tid<-tgeneid[n]
    
    df$gene_type[n]<-genes$gene_type[which(genes$gene_id==tid)]
  }
  
  write.csv(df,filepath,row.names = F)
}


add_gene_type('XIST_pattern_matched_p05_s1.csv',genes)
add_gene_type('XIST_pattern_matched_p05_s2.csv',genes)
add_gene_type('XIST_pattern_matched_p05_s3.csv',genes)




