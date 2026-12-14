
##### count sex type for each tissue in GTEx analysis
# only focus on smallbatch 
# "Cells - Cultured fibroblasts", "Whole Blood", "Spleen", "Cells - EBV-transformed lymphocytes", "Lung", "Liver"
setwd("/InverseExpression")
library(data.table)
library(dplyr)
library(tidyr)

samples<-read.csv('tableHeaders.csv',header=T)
anno<-read.csv('GTEx_Analysis_v11_Annotations_subjectPhenotypesDS.csv',header=T)

sb<-c("Cells - Cultured fibroblasts", "Whole Blood", "Spleen", "Cells - EBV-transformed lymphocytes", "Lung", "Liver")

samples<-samples[which(samples$SMTSD %in% sb),]

temp<-strsplit(samples$colName,'-',fixed=T)

samples$subject<-paste0(sapply(temp,'[[',1),'-',sapply(temp,'[[',2))

samples <- samples %>%
  left_join(anno[,c(1,2)],by=c('subject'='SUBJID'))

write.csv(table(samples$SMTSD,samples$SEX),'smallbatch_tissue_sex_count.csv')


