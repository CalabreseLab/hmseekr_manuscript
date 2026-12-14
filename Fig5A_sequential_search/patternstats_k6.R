#################################################
########## p0.05
setwd("/pattern")

library(Biostrings)
library(dplyr)
library(tidyr)


###################### process XIST files
# transcripts that contained a hit to Repeats A and F within its first 3kb
# followed by hits to both Repeats B1/2 
# followed by hits to D, followed by a hit to Repeat E. At p < 0.05


#### first get all transcripts that contain hits to all features
filelist05<-dir(path='./k6XIST_05/',pattern='*._wide.csv')

for (n in 1:length(filelist05)) {
  
  temp<-read.csv(paste0('./k6XIST_05/',filelist05[n]),header=T)
  
  temp<-temp[,c("seqName","total_unique_coverage")]
  
  colnames(temp)[2]<-paste0(gsub('_wide.csv','',filelist05[n]),'_tuc0.05')
  
  if (exists('comb')) {
    # only keep transcripts that has hits in both dfs
    comb<-inner_join(comb, temp, by = "seqName")
  } else {
    comb<-temp
  }
}

write.csv(comb,'k6transcripts_withallXISThits_p05.csv',row.names = F)
# 2781
sum(grepl('unspliced',comb$seqName)) # 2721 only 60 spliced transcripts

### go through the raw file one by one and check the pattern

xra<-read.csv('./k6XIST_05/XISTrA_raw.csv',header=T)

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
# 1494

xrf<-read.csv('./k6XIST_05/XISTrF_raw.csv',header=T)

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
# 996

# get the max for xra and xrf start as the mark for B12
xraf <- xra_collapsed %>%
  inner_join(xrf_collapsed, by = "seqName", suffix = c(".1", ".2")) %>%
  transmute(
    seqName,
    Start = pmax(Start.1, Start.2, na.rm = TRUE)
  )
# 996

xrb12<-read.csv('./k6XIST_05/XISTrB12_raw.csv',header=T)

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

# 926


xrd<-read.csv('./k6XIST_05/XISTrD_raw.csv',header=T)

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
# 805


xre<-read.csv('./k6XIST_05/XISTrE_raw.csv',header=T)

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
# 674

comb_fl<-semi_join(comb,xre_fl,by='seqName')

write.csv(comb_fl,'k6XIST_pattern_matched_p05.csv',row.names = F)


chromlist<-c(paste0('chr',c(1:22)),'chrX','chrY')

templist<-strsplit(comb_fl$seqName,'_',fixed=T)
(tempchrom<-unique(sapply(templist,'[[',2)))
# all has common chrom

rm(list=ls())
###################### process NEAT1 files
# contained a hit to NEAT1 domain #1 within its first 3kb, 
# followed by hits to domains #9 or 10, 
# followed by at least 1kb of hits to any domain from #11-16, 
# and lastly a hit do domain #22 At p < 0.05


#### first get all transcripts that contain hits to all features
filelist05<-dir(path='./k6NEAT1_05/',pattern='*._wide.csv')

for (n in 1:length(filelist05)) {
  
  temp<-read.csv(paste0('./k6NEAT1_05/',filelist05[n]),header=T)
  
  temp<-temp[,c("seqName","total_unique_coverage")]
  
  colnames(temp)[2]<-paste0(gsub('_wide.csv','',filelist05[n]),'_tuc0.05')
  
  if (exists('comb')) {
    # only keep transcripts that has hits in both dfs
    comb<-inner_join(comb, temp, by = "seqName")
  } else {
    comb<-temp
  }
}

chromlist<-c(paste0('chr',c(1:22)),'chrX','chrY')

templist<-strsplit(comb$seqName,'_',fixed=T)
tempchrom<-sapply(templist,'[[',2)
comb<-comb[(tempchrom %in% chromlist),]

write.csv(comb,'k6transcripts_withallNEAT1hits_p05.csv',row.names = F)
# 3585
sum(grepl('unspliced',comb$seqName)) # 3327

### go through the raw file one by one and check the pattern

n1<-read.csv('./k6NEAT1_05/NEAT1chk1_raw.csv',header=T)

# keep the rows/transcripts in xra that exists in comb
n1<-semi_join(n1,comb,by='seqName')

# check length 
length(unique(n1$seqName))

# filter for rows that has start <=3000
n1<-n1[which(n1$Start<=3000),]

n1<-n1[,c(1,4)]

n1_collapsed <- n1 %>%
  group_by(seqName) %>%
  summarise(
    Start   = min(Start,   na.rm = TRUE),
    .groups = "drop"
  )
# 3173

n910<-read.csv('./k6NEAT1_05/NEAT1chk910_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n910<-semi_join(n910,n1_collapsed,by='seqName')
# check length 
length(unique(n910$seqName))

# Check if xrb1 has at least one start > xraf$start (for that same name)
# If yes, then among xrb1 rows with start > xraf$start, pick the smallest such start
# Output name + that chosen start

n910_fl <- n910 %>%
  inner_join(n1_collapsed, by = "seqName", suffix = c(".n910", ".n1")) %>%
  filter(Start.n910 > Start.n1) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n910, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n910)

# 3157

n1116<-read.csv('./k6NEAT1_05/NEAT1chk1116_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n1116<-semi_join(n1116,n910_fl,by='seqName')
# check length 
length(unique(n1116$seqName))

# Check if xrb1 has at least one start > xraf$start (for that same name)
# If yes, then among xrb1 rows with start > xraf$start, pick the smallest such start
# Output name + that chosen start

n1116_fl <- n1116 %>%
  inner_join(n910_fl, by = "seqName", suffix = c(".n1116", ".n910")) %>%
  filter(Start.n1116 > Start.n910) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n1116, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n1116)
# 3060

# require the unique coverage > 1kb in n1116
tuc_n1116<-read.csv('./k6NEAT1_05/NEAT1chk1116_wide.csv',header=T)
tuc_n1116<-tuc_n1116[which(tuc_n1116$total_unique_coverage>=1000),]
# 6622
n1116_fl<-semi_join(n1116_fl,tuc_n1116,by='seqName')
# 2837


n22<-read.csv('./k6NEAT1_05/NEAT1chk22_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n22<-semi_join(n22,n1116_fl,by='seqName')
# check length 
length(unique(n22$seqName))

n22_fl <- n22 %>%
  inner_join(n1116_fl, by = "seqName", suffix = c(".n22", ".n1116")) %>%
  filter(Start.n22 > Start.n1116) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n22, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n22)
# 2003


comb_fl<-semi_join(comb,n22_fl,by='seqName')

write.csv(comb_fl,'k6NEAT1_pattern_matched_p05.csv',row.names = F)
rm(list=ls())
###########################################################
####### p0.01
setwd("/pattern")

library(Biostrings)
library(dplyr)
library(tidyr)


###################### process XIST files
# transcripts that contained a hit to Repeats A and F within its first 3kb
# followed by hits to both Repeats B1/2 
# followed by hits to D, followed by a hit to Repeat E. At p < 0.05


#### first get all transcripts that contain hits to all features
filelist05<-dir(path='./k6XIST_01/',pattern='*._wide.csv')

for (n in 1:length(filelist05)) {
  
  temp<-read.csv(paste0('./k6XIST_01/',filelist05[n]),header=T)
  
  temp<-temp[,c("seqName","total_unique_coverage")]
  
  colnames(temp)[2]<-paste0(gsub('_wide.csv','',filelist05[n]),'_tuc0.01')
  
  if (exists('comb')) {
    # only keep transcripts that has hits in both dfs
    comb<-inner_join(comb, temp, by = "seqName")
  } else {
    comb<-temp
  }
}

write.csv(comb,'k6transcripts_withallXISThits_p01.csv',row.names = F)
# 344
sum(grepl('unspliced',comb$seqName)) # 342 only 2 spliced transcripts

### go through the raw file one by one and check the pattern

xra<-read.csv('./k6XIST_01/XISTrA_raw.csv',header=T)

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
# 74

xrf<-read.csv('./k6XIST_01/XISTrF_raw.csv',header=T)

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
# 5

# get the max for xra and xrf start as the mark for B12
xraf <- xra_collapsed %>%
  inner_join(xrf_collapsed, by = "seqName", suffix = c(".1", ".2")) %>%
  transmute(
    seqName,
    Start = pmax(Start.1, Start.2, na.rm = TRUE)
  )
# 5

xrb12<-read.csv('./k6XIST_01/XISTrB12_raw.csv',header=T)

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

# 5


xrd<-read.csv('./k6XIST_01/XISTrD_raw.csv',header=T)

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
# 5


xre<-read.csv('./k6XIST_01/XISTrE_raw.csv',header=T)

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
# 4

comb_fl<-semi_join(comb,xre_fl,by='seqName')

write.csv(comb_fl,'k6XIST_pattern_matched_p01.csv',row.names = F)


chromlist<-c(paste0('chr',c(1:22)),'chrX','chrY')

templist<-strsplit(comb_fl$seqName,'_',fixed=T)
(tempchrom<-sapply(templist,'[[',2))
# all has common chrom

rm(list=ls())
###################### process NEAT1 files
# contained a hit to NEAT1 domain #1 within its first 3kb, 
# followed by hits to domains #9 or 10, 
# followed by at least 1kb of hits to any domain from #11-16, 
# and lastly a hit do domain #22 At p < 0.05


#### first get all transcripts that contain hits to all features
filelist05<-dir(path='./k6NEAT1_01/',pattern='*._wide.csv')

for (n in 1:length(filelist05)) {
  
  temp<-read.csv(paste0('./k6NEAT1_01/',filelist05[n]),header=T)
  
  temp<-temp[,c("seqName","total_unique_coverage")]
  
  colnames(temp)[2]<-paste0(gsub('_wide.csv','',filelist05[n]),'_tuc0.01')
  
  if (exists('comb')) {
    # only keep transcripts that has hits in both dfs
    comb<-inner_join(comb, temp, by = "seqName")
  } else {
    comb<-temp
  }
}

chromlist<-c(paste0('chr',c(1:22)),'chrX','chrY')

templist<-strsplit(comb$seqName,'_',fixed=T)
tempchrom<-sapply(templist,'[[',2)
comb<-comb[(tempchrom %in% chromlist),]

write.csv(comb,'k6transcripts_withallNEAT1hits_p01.csv',row.names = F)
# 804
sum(grepl('unspliced',comb$seqName)) # 791

### go through the raw file one by one and check the pattern

n1<-read.csv('./k6NEAT1_01/NEAT1chk1_raw.csv',header=T)

# keep the rows/transcripts in xra that exists in comb
n1<-semi_join(n1,comb,by='seqName')

# check length 
length(unique(n1$seqName))

# filter for rows that has start <=3000
n1<-n1[which(n1$Start<=3000),]

n1<-n1[,c(1,4)]

n1_collapsed <- n1 %>%
  group_by(seqName) %>%
  summarise(
    Start   = min(Start,   na.rm = TRUE),
    .groups = "drop"
  )
# 610

n910<-read.csv('./k6NEAT1_01/NEAT1chk910_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n910<-semi_join(n910,n1_collapsed,by='seqName')
# check length 
length(unique(n910$seqName))

# Check if xrb1 has at least one start > xraf$start (for that same name)
# If yes, then among xrb1 rows with start > xraf$start, pick the smallest such start
# Output name + that chosen start

n910_fl <- n910 %>%
  inner_join(n1_collapsed, by = "seqName", suffix = c(".n910", ".n1")) %>%
  filter(Start.n910 > Start.n1) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n910, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n910)

# 607

n1116<-read.csv('./k6NEAT1_01/NEAT1chk1116_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n1116<-semi_join(n1116,n910_fl,by='seqName')
# check length 
length(unique(n1116$seqName))

# Check if xrb1 has at least one start > xraf$start (for that same name)
# If yes, then among xrb1 rows with start > xraf$start, pick the smallest such start
# Output name + that chosen start

n1116_fl <- n1116 %>%
  inner_join(n910_fl, by = "seqName", suffix = c(".n1116", ".n910")) %>%
  filter(Start.n1116 > Start.n910) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n1116, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n1116)
# 559

# require the unique coverage > 1kb in n1116
tuc_n1116<-read.csv('./k6NEAT1_01/NEAT1chk1116_wide.csv',header=T)
tuc_n1116<-tuc_n1116[which(tuc_n1116$total_unique_coverage>=1000),]
# 6175
n1116_fl<-semi_join(n1116_fl,tuc_n1116,by='seqName')
# 559


n22<-read.csv('./k6NEAT1_01/NEAT1chk22_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n22<-semi_join(n22,n1116_fl,by='seqName')
# check length 
length(unique(n22$seqName))

n22_fl <- n22 %>%
  inner_join(n1116_fl, by = "seqName", suffix = c(".n22", ".n1116")) %>%
  filter(Start.n22 > Start.n1116) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n22, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n22)
# 408


comb_fl<-semi_join(comb,n22_fl,by='seqName')

write.csv(comb_fl,'k6NEAT1_pattern_matched_p01.csv',row.names = F)


rm(list=ls())
###########################################################
########### p0.001
setwd("/pattern")

library(Biostrings)
library(dplyr)
library(tidyr)


###################### process XIST files
# transcripts that contained a hit to Repeats A and F within its first 3kb
# followed by hits to both Repeats B1/2 
# followed by hits to D, followed by a hit to Repeat E. At p < 0.05


#### first get all transcripts that contain hits to all features
filelist05<-dir(path='./k6XIST_001/',pattern='*._wide.csv')

for (n in 1:length(filelist05)) {
  
  temp<-read.csv(paste0('./k6XIST_001/',filelist05[n]),header=T)
  
  temp<-temp[,c("seqName","total_unique_coverage")]
  
  colnames(temp)[2]<-paste0(gsub('_wide.csv','',filelist05[n]),'_tuc0.001')
  
  if (exists('comb')) {
    # only keep transcripts that has hits in both dfs
    comb<-inner_join(comb, temp, by = "seqName")
  } else {
    comb<-temp
  }
}

write.csv(comb,'k6transcripts_withallXISThits_p001.csv',row.names = F)
# 2
sum(grepl('unspliced',comb$seqName)) # 1

### go through the raw file one by one and check the pattern

xra<-read.csv('./k6XIST_001/XISTrA_raw.csv',header=T)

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
# 2

xrf<-read.csv('./k6XIST_001/XISTrF_raw.csv',header=T)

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
# 2

# get the max for xra and xrf start as the mark for B12
xraf <- xra_collapsed %>%
  inner_join(xrf_collapsed, by = "seqName", suffix = c(".1", ".2")) %>%
  transmute(
    seqName,
    Start = pmax(Start.1, Start.2, na.rm = TRUE)
  )
# 2

xrb12<-read.csv('./k6XIST_001/XISTrB12_raw.csv',header=T)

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

# 2


xrd<-read.csv('./k6XIST_001/XISTrD_raw.csv',header=T)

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
# 2


xre<-read.csv('./k6XIST_001/XISTrE_raw.csv',header=T)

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
# 2

comb_fl<-semi_join(comb,xre_fl,by='seqName')

write.csv(comb_fl,'k6XIST_pattern_matched_p001.csv',row.names = F)


chromlist<-c(paste0('chr',c(1:22)),'chrX','chrY')

templist<-strsplit(comb_fl$seqName,'_',fixed=T)
tempchrom<-sapply(templist,'[[',2)
# all has common chrom
rm(list=ls())

###################### process NEAT1 files
# contained a hit to NEAT1 domain #1 within its first 3kb, 
# followed by hits to domains #9 or 10, 
# followed by at least 1kb of hits to any domain from #11-16, 
# and lastly a hit do domain #22 At p < 0.05


#### first get all transcripts that contain hits to all features
filelist05<-dir(path='./k6NEAT1_001/',pattern='*._wide.csv')

for (n in 1:length(filelist05)) {
  
  temp<-read.csv(paste0('./k6NEAT1_001/',filelist05[n]),header=T)
  
  temp<-temp[,c("seqName","total_unique_coverage")]
  
  colnames(temp)[2]<-paste0(gsub('_wide.csv','',filelist05[n]),'_tuc0.001')
  
  if (exists('comb')) {
    # only keep transcripts that has hits in both dfs
    comb<-inner_join(comb, temp, by = "seqName")
  } else {
    comb<-temp
  }
}


chromlist<-c(paste0('chr',c(1:22)),'chrX','chrY')

templist<-strsplit(comb$seqName,'_',fixed=T)
tempchrom<-sapply(templist,'[[',2)
comb<-comb[(tempchrom %in% chromlist),]

write.csv(comb,'k6transcripts_withallNEAT1hits_p001.csv',row.names = F)
# 2
sum(grepl('unspliced',comb$seqName)) # 2

### go through the raw file one by one and check the pattern

n1<-read.csv('./k6NEAT1_001/NEAT1chk1_raw.csv',header=T)

# keep the rows/transcripts in xra that exists in comb
n1<-semi_join(n1,comb,by='seqName')

# check length 
length(unique(n1$seqName))

# filter for rows that has start <=3000
n1<-n1[which(n1$Start<=3000),]

n1<-n1[,c(1,4)]

n1_collapsed <- n1 %>%
  group_by(seqName) %>%
  summarise(
    Start   = min(Start,   na.rm = TRUE),
    .groups = "drop"
  )
# 2

n910<-read.csv('./k6NEAT1_001/NEAT1chk910_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n910<-semi_join(n910,n1_collapsed,by='seqName')
# check length 
length(unique(n910$seqName))

# Check if xrb1 has at least one start > xraf$start (for that same name)
# If yes, then among xrb1 rows with start > xraf$start, pick the smallest such start
# Output name + that chosen start

n910_fl <- n910 %>%
  inner_join(n1_collapsed, by = "seqName", suffix = c(".n910", ".n1")) %>%
  filter(Start.n910 > Start.n1) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n910, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n910)

# 2

n1116<-read.csv('./k6NEAT1_001/NEAT1chk1116_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n1116<-semi_join(n1116,n910_fl,by='seqName')
# check length 
length(unique(n1116$seqName))

# Check if xrb1 has at least one start > xraf$start (for that same name)
# If yes, then among xrb1 rows with start > xraf$start, pick the smallest such start
# Output name + that chosen start

n1116_fl <- n1116 %>%
  inner_join(n910_fl, by = "seqName", suffix = c(".n1116", ".n910")) %>%
  filter(Start.n1116 > Start.n910) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n1116, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n1116)
# 2

# require the unique coverage > 1kb in n1116
tuc_n1116<-read.csv('./k6NEAT1_001/NEAT1chk1116_wide.csv',header=T)
tuc_n1116<-tuc_n1116[which(tuc_n1116$total_unique_coverage>=1000),]
# 2019
n1116_fl<-semi_join(n1116_fl,tuc_n1116,by='seqName')
# 2


n22<-read.csv('./k6NEAT1_001/NEAT1chk22_raw.csv',header=T)

# keep the rows/transcripts exist after filtering
n22<-semi_join(n22,n1116_fl,by='seqName')
# check length 
length(unique(n22$seqName))

n22_fl <- n22 %>%
  inner_join(n1116_fl, by = "seqName", suffix = c(".n22", ".n1116")) %>%
  filter(Start.n22 > Start.n1116) %>%                          # keep only df2 starts above df1 start
  group_by(seqName) %>%
  slice_min(order_by = Start.n22, n = 1, with_ties = FALSE) %>%  # pick smallest such start
  ungroup() %>%
  transmute(seqName, Start = Start.n22)
# 1


comb_fl<-semi_join(comb,n22_fl,by='seqName')

write.csv(comb_fl,'k6NEAT1_pattern_matched_p001.csv',row.names = F)
rm(list=ls())
####################################
# add gene biotype to the matched transcripts

setwd("/pattern")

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


add_gene_type('k6XIST_pattern_matched_p05.csv',genes)
add_gene_type('k6XIST_pattern_matched_p01.csv',genes)
add_gene_type('k6XIST_pattern_matched_p001.csv',genes)

add_gene_type('k6NEAT1_pattern_matched_p05.csv',genes)
add_gene_type('k6NEAT1_pattern_matched_p01.csv',genes)
add_gene_type('k6NEAT1_pattern_matched_p001.csv',genes)


###############################################
# histogram (count) plot of the log2 length of all transcripts, 
# and the XN like transcripts
setwd("XNM/pattern")

library(Biostrings)
library(dplyr)
library(tidyr)
library(ggplot2)

comb<-readDNAStringSet('v47_filtered_ot1fixed_combined.fa')
# 15293

seqlen<-data.frame(
  seqName=names(comb),
  length=width(comb),
  stringsAsFactors = F
)

seqlen$group<-'all'

xlike<-read.csv('k6XIST_pattern_matched_p05.csv',header=T)
nlike<-read.csv('k6NEAT1_pattern_matched_p01.csv',header=T)

xlike<- xlike %>%
  left_join(seqlen,by='seqName')

xlike<-xlike[,c('seqName','length')]

xlike$group<-'Xlike'

nlike<- nlike %>%
  left_join(seqlen,by='seqName')

nlike<-nlike[,c('seqName','length')]

nlike$group<-'Nlike'

combplot<-rbind(seqlen,xlike,nlike)
combplot$group<-factor(combplot$group,levels=c('all','Xlike','Nlike'))

# Create the plot
p<-ggplot() +
  geom_histogram(data = combplot, aes(x = length, y = after_stat(count), fill=group,color=group), 
                 bins=30, position='identity',alpha=0.8) +
  scale_y_continuous(name = "Count",breaks=seq(from=0, to=2000, by=500)) +
  labs(x = "All vs X/N Like",y = "Count") +
  scale_x_log10()+
  scale_color_manual(values=c('#000000','#7670b2','#d95f02'))+
  scale_fill_manual(values=c('#bbbbbb','#9b96c7','#fd9d53'))+
  theme(panel.background=element_rect(fill='white'),
        panel.grid.major=element_blank(),
        axis.line.x = element_line(color="black", linewidth = 0.5),
        axis.line.y = element_line(color="black", linewidth = 0.5),
        legend.position='none',
        axis.title.x = element_text(size = 26),
        axis.title.y = element_text(size = 26),
        axis.text.x=element_text(size=26),
        axis.text.y=element_text(size=26))



ggsave("allvsXNlike_hist_transcriptLen_k6.pdf", plot = p, width = 5.5, height = 5, units = "in")








