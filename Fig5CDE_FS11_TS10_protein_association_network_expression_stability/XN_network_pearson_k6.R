# quantify 32 protein RBP network similarities between all unspliced transcripts
setwd("/eCLIP_peakbams")
#################################################
# Make histograms and csv table of all 19295 transcripts network Pearson r values relative to XN
# replace NAs in the edge weights with 0
#################################################
library(dplyr)
library(data.table)

dt<-fread('comb_allgenes_cor_XNpattern.csv',header=T)

gene_cols <- setdiff(names(dt), c('RBP1','RBP2'))

# convert non-id columns to double (in place)
dt[, (gene_cols) := lapply(.SD, as.double), .SDcols = gene_cols]



long_dt <- melt(
  dt,
  id.vars = c('RBP1','RBP2'),
  variable.name = "transcript",
  value.name = "Weight",
  variable.factor = FALSE
)


long_dt$Weight[is.na(long_dt$Weight)]<-0

rm(dt)
dt<-long_dt
rm(long_dt)

dt$RBP1<-gsub('_norm','',dt$RBP1)
dt$RBP2<-gsub('_norm','',dt$RBP2)

######## subset X and N RBP list for its own pearson
xlist<-read.csv('top5RBP_Xmodule_k6.csv',header=T)
# 24
nlist<-read.csv('top5RBP_Nmodule_k6.csv',header=T)
# 19

xdt<-dt[which(dt$RBP1 %in% xlist$x & dt$RBP2 %in% xlist$x),]
ndt<-dt[which(dt$RBP1 %in% nlist$x & dt$RBP2 %in% nlist$x),]

xist<-'XIST_chrX_73820649_73852723_-_ENSG00000229807.14_ENSG00000229807.14.unspliced'
neat1<-'NEAT1_chr11_65422278_65445540_+_ENSG00000245532.12_ENST00000501122.3.monoexonic.unspliced'


# loop thru all genes against XN
xn <- data.table(
  transcript = character(),
  xist_r = numeric(),
  neat1_r = numeric()
)

genelist<-unique(dt$transcript)

# Filter rows for each gene using data.table's syntax
txdt <- xdt[transcript == xist]
# 210
tndt <- ndt[transcript == neat1]
# 153

for (n in 1:length(genelist)) {
  
  if (n %% 100 ==0) {print(n)}
  
  g<-genelist[n]
  
  txdt2 <- xdt[transcript == g]
  tndt2 <- ndt[transcript == g]
  
  # Check if the RBP1 and RBP2 are the same
  if (all(txdt$RBP1 == txdt2$RBP1 & txdt$RBP2 == txdt2$RBP2) &
          all(tndt$RBP1 == tndt2$RBP1 & tndt$RBP2 == tndt2$RBP2)) {
    xcor <- cor(txdt$Weight, txdt2$Weight, method = "pearson")
    ncor <- cor(tndt$Weight, tndt2$Weight, method = "pearson")
  } else {
    print('RBP1 and RBP2 matching problem')
    break
  }
  
  
  
  temp <- data.table(
    transcript = g,
    xist_r = xcor,
    neat1_r = ncor
  )
  
  xn<-rbindlist(list(xn, temp))
  
}

# still NA exists, as there are genes with all NAs as the edge weights before
# list all NA genes
xn$transcript[is.na(xn$xist_r)]
# 481
xn$transcript[is.na(xn$neat1_r)]
# 563

xn$xist_perct<-NA
xn$neat1_perct<-NA

for (n in 1:nrow(xn)) {
  
  if (!is.na(xn$xist_r[n])){
    xn$xist_perct[n]<-sum(xn$xist_r[n]>=xn$xist_r,na.rm=T)*100/sum(!is.na(xn$xist_r))
  }
  
  if (!is.na(xn$neat1_r[n])){
    xn$neat1_perct[n]<-sum(xn$neat1_r[n]>=xn$neat1_r,na.rm=T)*100/sum(!is.na(xn$neat1_r))
  }
  
}

colnames(xn)<-c('transcript','XIST_r','NEAT1_r','XIST_perct','NEAT1_perct')
xn<-xn[,c(1,2,4,3,5)]
write.csv(xn,'XN_vs_all_pearson_r_network_NA0_k6.csv',row.names = F)


###################################
# test for XN similar ones against all unspliced
setwd("/RBP_network")
library(dplyr)

networkr<-read.csv('XN_vs_all_pearson_r_network_NA0_k6.csv',header=T)

nlike<-read.csv('./k6NEAT1_pattern_matched_p01.csv',header=T)
xlike<-read.csv('./k6XIST_pattern_matched_p05.csv',header=T)



ngene<-nlike$seqName[grepl('unspliced',nlike$seqName)]
xgene<-xlike$seqName[grepl('unspliced',xlike$seqName)]
# removed XIST spliced and 
# NOPCHAP1_chr12_104986316_105074197_+_ENSG00000151131.11_ENST00000552951.7


ndist<-networkr$NEAT1_r[networkr$transcript %in% ngene]
xdist<-networkr$XIST_r[networkr$transcript %in% xgene]

xplot<-data.frame(rval=c(xdist,networkr$XIST_r),
                  grp=c(rep('XISTlike',times=length(xdist)),
                        rep('All',times=nrow(networkr))))

nplot<-data.frame(rval=c(ndist,networkr$NEAT1_r),
                  grp=c(rep('NEAT1like',times=length(ndist)),
                        rep('All',times=nrow(networkr))))

library(ggplot2) 

p<-ggplot() +
  geom_density(data = xplot, aes(rval,color=grp),linewidth=2) +
  labs(x = "Network Pearson's r values",y = "Density") +
  scale_color_manual(values=c('#000000','#7570b3'))+
  coord_cartesian(xlim=c(-0.25,0.55))+
  scale_x_continuous(breaks=seq(from=-0.25, to=0.55, by=0.25),labels = scales::number_format(accuracy = 0.01))+
  theme(panel.background=element_rect(fill='white'),
        panel.grid.major=element_line(color="grey", linewidth = 0.5),
        axis.line.x = element_line(color="black", linewidth = 0.5),
        axis.line.y = element_line(color="black", linewidth = 0.5),
        legend.position='top',
        legend.title = element_blank(),
        legend.text = element_text(size = 26),
        axis.title.x = element_text(size = 26),
        axis.title.y = element_text(size = 26),
        axis.text.x=element_text(size=26, angle = 45, vjust=0.5),
        axis.text.y=element_text(size=26))


ggsave("Xlikevsall_pearson_network_density_k6.pdf", plot = p, width = 5.5, height = 5, units = "in")



p<-ggplot() +
  geom_density(data = nplot, aes(rval,color=grp),linewidth=2) +
  labs(x = "Network Pearson's r values",y = "Density") +
  scale_color_manual(values=c('#000000','#d95f02'))+
  coord_cartesian(xlim=c(-0.25,0.9))+
  scale_x_continuous(breaks=seq(from=-0.25, to=0.75, by=0.25),labels = scales::number_format(accuracy = 0.01))+
  theme(panel.background=element_rect(fill='white'),
        panel.grid.major=element_line(color="grey", linewidth = 0.5),
        axis.line.x = element_line(color="black", linewidth = 0.5),
        axis.line.y = element_line(color="black", linewidth = 0.5),
        legend.position='top',
        legend.title = element_blank(),
        legend.text = element_text(size = 26),
        axis.title.x = element_text(size = 26),
        axis.title.y = element_text(size = 26),
        axis.text.x=element_text(size=26, angle = 45, vjust=0.5),
        axis.text.y=element_text(size=26))


ggsave("Nlikevsall_pearson_network_density_k6.pdf", plot = p, width = 5.5, height = 5, units = "in")

########## stats

# use linear model to compare pearson r while controlling for length
get_len<-function(df,colname) {
  temp<-strsplit(df[[colname]],'_',fixed=T)
  starts<-as.numeric(sapply(temp,'[[',3))
  ends<-as.numeric(sapply(temp,'[[',4))
  df$length<-ends-starts
  
  return(df)
}

networkr<-get_len(networkr,"transcript")


# XIST
networkr$group<-'all'
xset<-networkr[(networkr$transcript %in% xgene),]
xset$group<-'Xlike'
comb<-rbind(networkr,xset)
comb$group<-factor(comb$group,levels=c('all','Xlike'))
table(comb$group)
md<-lm(XIST_r~group+log(length),data=comb)

# first test if log(len) and r has a linear relationship
# if so means, linear length adjustment is adequate 
# otherwise, we might need to use a spline to capture the relationship
par(mfrow = c(2, 2))
plot(md)
# check residuals vs fitted to see if it is linear or curved
# if it is linear then good
# we can also construct a spline model that describe a polynomial relationship
# between log(len) and r and use ANOVA to compare the model

summary(md) 
# check groupXlike 
# calculate one-sided p val - greater
# first need to check if the estimate is positive - means a positive shift
# if so the one-sided pval is just the pval for groupXlike / 2
mdres<-coef(summary(md))
estimate <- mdres["groupXlike", "Estimate"]
p_two_sided <- mdres["groupXlike", "Pr(>|t|)"]
# 0.03470393
p_one_sided <- if (estimate > 0) {
  p_two_sided / 2
} else {
  1 - p_two_sided / 2
}

# 0.01735196


# NEAT1
networkr$group<-'all'
nset<-networkr[(networkr$transcript %in% ngene),]
nset$group<-'Nlike'
comb<-rbind(networkr,nset)
comb$group<-factor(comb$group,levels=c('all','Nlike'))
table(comb$group)
md<-lm(NEAT1_r~group+log(length),data=comb)

# first test if log(len) and r has a linear relationship
# if so means, linear length adjustment is adequate 
# otherwise, we might need to use a spline to capture the relationship
par(mfrow = c(2, 2))
plot(md)
# check residuals vs fitted to see if it is linear or curved
# if it is linear then good
# we can also construct a spline model that describe a polynomial relationship
# between log(len) and r and use ANOVA to compare the model

summary(md) 
# check groupXlike 
# calculate one-sided p val - greater
# first need to check if the estimate is positive - means a positive shift
# if so the one-sided pval is just the pval for groupXlike / 2
(mdres<-coef(summary(md)))
estimate <- mdres["groupNlike", "Estimate"]
p_two_sided <- mdres["groupNlike", "Pr(>|t|)"]
# 4.694669e-36
p_one_sided <- if (estimate > 0) {
  p_two_sided / 2
} else {
  1 - p_two_sided / 2
}
# 2.347334e-36


#############################################
# check relative stability of X and N like transcripts against all unspliced
setwd("/RBP_network")

library(dplyr)

unspliced<-read.csv('XN_vs_all_pearson_r_network_NA0_k6.csv',header=T)

nlike<-read.csv('./k6NEAT1_pattern_matched_p01.csv',header=T)
xlike<-read.csv('./k6XIST_pattern_matched_p05.csv',header=T)

stab<-read.table('combined_tpm_table_v47_biotype_length_stability_fraction_chromatin_association_01_22_25.tsv',header=T,sep='\t')

# use all unspliced as the background + XIST spliced 
bkglist<-c(unspliced$transcript,
           "XIST_chrX_73820649_73852723_-_ENSG00000229807.14_ENST00000429829.6")
# 6664
# XIST spliced 

# only keep the bkglist of transcript
stab<-stab[(stab$transcript_name %in% bkglist),]
# 6664
sum(stab$K_bru0_1+stab$K_bru0_2<=0)
# 62

stab$stability<-(stab$K_bru6_1+stab$K_bru6_2)/(stab$K_bru0_1+stab$K_bru0_2+0.125)
stab$expression<-(stab$K_tot_1+stab$K_tot_2)/2
# 6664 genes

stab<-stab[,c('transcript_name','stability','expression')]


ngene<-data.frame(transcript_name=nlike$seqName[grepl('unspliced',nlike$seqName)]) # 917
xgene<-data.frame(transcript_name=xlike$seqName[grepl('unspliced|XIST',xlike$seqName)]) # 87


ngenestab<-merge(ngene,stab,by.x = 'transcript_name',by.y = 'transcript_name',all.x=T)
xgenestab<-merge(xgene,stab,by.x = 'transcript_name',by.y = 'transcript_name',all.x=T)

ngenestab$grp='NEAT1like'
xgenestab$grp='XISTlike'
stab$grp='All'

sum(stab$stability==0) # 68
sum(xgenestab$stability==0) # 0 
sum(ngenestab$stability==0) # 0


stabplot<-rbind(xgenestab,ngenestab,stab)
# 7668

xnlines<-stab[grepl('NEAT1|XIST',stab$transcript_name),]
xnlines<-xnlines[c(1,3),]
xnlines$geneName<-c('NEAT1','XIST')

range(stabplot$stability)


median(ngenestab$stability)
median(xgenestab$stability)
median(stab$stability)

library(ggplot2) 
library(ggrepel)

p<-ggplot() +
  geom_density(data = stabplot, aes(stability,color=grp),
               linewidth=1.5,n=10000) +
  labs(x = "Bruseq stability",y = "Density") +
  scale_color_manual(values=c('#000000','#d95f02','#7570b3'))+
  coord_cartesian(xlim=c(0,2))+
  scale_x_continuous(breaks=seq(from=0, to=2, by=0.5))+
  theme(panel.background=element_rect(fill='white'),
        panel.grid.major=element_line(color="grey", linewidth = 0.5),
        axis.line.x = element_line(color="black", linewidth = 0.5),
        axis.line.y = element_line(color="black", linewidth = 0.5),
        legend.position='top',
        legend.title = element_blank(),
        legend.text = element_text(size = 26),
        axis.title.x = element_text(size = 26),
        axis.title.y = element_text(size = 26),
        axis.text.x=element_text(size=26, angle = 45, vjust=0.5),
        axis.text.y=element_text(size=26))+
  geom_vline(data = xnlines, aes(xintercept = stability), color = "black", linetype = "solid",linewidth=1.0)+
  geom_text_repel(data = xnlines, aes(x = stability, y = c(2.2,1.5), label = geneName), 
                  size = 8, nudge_x = 0, direction = "y", hjust = -0.05, vjust = -0.3,
                  segment.color = "darkred",   # Color of the connecting line
                  segment.size = 0.5,       # Thickness of the connecting line
                  segment.linetype = "solid",
                  max.overlaps=20,
                  force=3)


ggsave("XNlikevsunspliced_Bruseqstab.pdf", plot = p, width = 5.5, height = 5, units = "in")


range(stabplot$expression)

median(ngenestab$expression)
median(xgenestab$expression)
median(stab$expression)

p<-ggplot() +
  geom_density(data = stabplot, aes(expression,color=grp),
               linewidth=1.5,n=50000) +
  labs(x = "Total Expression",y = "Density") +
  scale_color_manual(values=c('#000000','#d95f02','#7570b3'))+
  coord_cartesian(xlim=c(0,2.1))+
  scale_x_continuous(breaks=seq(from=0, to=2, by=0.25))+
  theme(panel.background=element_rect(fill='white'),
        panel.grid.major=element_line(color="grey", linewidth = 0.5),
        axis.line.x = element_line(color="black", linewidth = 0.5),
        axis.line.y = element_line(color="black", linewidth = 0.5),
        legend.position='top',
        legend.title = element_blank(),
        legend.text = element_text(size = 26),
        axis.title.x = element_text(size = 26),
        axis.title.y = element_text(size = 26),
        axis.text.x=element_text(size=26, angle = 45, vjust=0.5),
        axis.text.y=element_text(size=26))+
  geom_vline(data = xnlines, aes(xintercept = expression), color = "black", linetype = "solid",linewidth=1.0)+
  geom_text_repel(data = xnlines, aes(x = expression, y = c(2,4), label = geneName), 
                  size = 8, nudge_x = 0, direction = "y", hjust = -0.05, vjust = -0.3,
                  segment.color = "darkred",   # Color of the connecting line
                  segment.size = 0.5,       # Thickness of the connecting line
                  segment.linetype = "solid",
                  max.overlaps=20,
                  force=3)


ggsave("XNlikevsunspliced_expression.pdf", plot = p, width = 5.5, height = 5, units = "in")

# stats of stability
wilcox.test(xgenestab$stability,stab$stability,alternative='greater')$p.value
wilcox.test(ngenestab$stability,stab$stability,alternative='greater')$p.value
wilcox.test(xgenestab$stability,ngenestab$stability,alternative='greater')$p.value

# stats of expression
wilcox.test(xgenestab$expression,stab$expression,alternative='greater')$p.value
wilcox.test(ngenestab$expression,stab$expression,alternative='greater')$p.value
wilcox.test(xgenestab$expression,ngenestab$expression,alternative='greater')$p.value


wilcox.test(xgenestab$expression,stab$expression,alternative='less')$p.value
wilcox.test(ngenestab$expression,stab$expression,alternative='less')$p.value
wilcox.test(xgenestab$expression,ngenestab$expression,alternative='less')$p.value

#############################################
# check relative stability of X and N like transcripts against all unspliced + spliced
setwd("/RBP_network")

library(dplyr)
library(Biostrings)

bkg<-readDNAStringSet('./v47_filtered_ot1fixed_combined.fa')
bkglist<-names(bkg)
# 15293

nlike<-read.csv('./NEAT1_pattern_matched_p01.csv',header=T)
xlike<-read.csv('./XIST_pattern_matched_p05.csv',header=T)

stab<-read.table('combined_tpm_table_v47_biotype_length_stability_fraction_chromatin_association_01_22_25.tsv',header=T,sep='\t')


# only keep the bkglist of transcript
stab<-stab[(stab$transcript_name %in% bkglist),]
# 15293
sum(stab$K_bru0_1+stab$K_bru0_2<=0)
# 1647

stab$stability<-(stab$K_bru6_1+stab$K_bru6_2)/(stab$K_bru0_1+stab$K_bru0_2+0.125)
stab$expression<-(stab$K_tot_1+stab$K_tot_2)/2


stab<-stab[,c('transcript_name','stability','expression')]


ngene<-data.frame(transcript_name=nlike$seqName) # 918
xgene<-data.frame(transcript_name=xlike$seqName) # 88


ngenestab<-merge(ngene,stab,by.x = 'transcript_name',by.y = 'transcript_name',all.x=T)
xgenestab<-merge(xgene,stab,by.x = 'transcript_name',by.y = 'transcript_name',all.x=T)

ngenestab$grp='NEAT1like'
xgenestab$grp='XISTlike'
stab$grp='All'

sum(stab$stability==0) # 1093
sum(xgenestab$stability==0) # 0 
sum(ngenestab$stability==0) # 0


stabplot<-rbind(xgenestab,ngenestab,stab)
# 16299

xnlines<-stab[grepl('NEAT1|XIST',stab$transcript_name),]
xnlines<-xnlines[c(1,3),]
xnlines$geneName<-c('NEAT1','XIST')

range(stabplot$stability)


median(ngenestab$stability)
median(xgenestab$stability)
median(stab$stability)

library(ggplot2) 
library(ggrepel)

p<-ggplot() +
  geom_density(data = stabplot, aes(stability,color=grp),
               linewidth=1.5,n=10000) +
  labs(x = "Bruseq stability",y = "Density") +
  scale_color_manual(values=c('#000000','#d95f02','#7570b3'))+
  coord_cartesian(xlim=c(0,5))+
  scale_x_continuous(breaks=seq(from=0, to=5, by=1))+
  theme(panel.background=element_rect(fill='white'),
        panel.grid.major=element_line(color="grey", linewidth = 0.5),
        axis.line.x = element_line(color="black", linewidth = 0.5),
        axis.line.y = element_line(color="black", linewidth = 0.5),
        legend.position='top',
        legend.title = element_blank(),
        legend.text = element_text(size = 26),
        axis.title.x = element_text(size = 26),
        axis.title.y = element_text(size = 26),
        axis.text.x=element_text(size=26, angle = 45, vjust=0.5),
        axis.text.y=element_text(size=26))+
  geom_vline(data = xnlines, aes(xintercept = stability), color = "black", linetype = "solid",linewidth=1.0)+
  geom_text_repel(data = xnlines, aes(x = stability, y = c(2.2,1.5), label = geneName), 
                  size = 8, nudge_x = 0, direction = "y", hjust = -0.05, vjust = -0.3,
                  segment.color = "darkred",   # Color of the connecting line
                  segment.size = 0.5,       # Thickness of the connecting line
                  segment.linetype = "solid",
                  max.overlaps=20,
                  force=3)


ggsave("XNlikevsALL_Bruseqstab.pdf", plot = p, width = 5.5, height = 5, units = "in")


range(stabplot$expression)

median(ngenestab$expression)
median(xgenestab$expression)
median(stab$expression)

p<-ggplot() +
  geom_density(data = stabplot, aes(expression,color=grp),
               linewidth=1.5,n=50000) +
  labs(x = "Total Expression",y = "Density") +
  scale_color_manual(values=c('#000000','#d95f02','#7570b3'))+
  coord_cartesian(xlim=c(0,3))+
  scale_x_continuous(breaks=seq(from=0, to=3, by=1))+
  theme(panel.background=element_rect(fill='white'),
        panel.grid.major=element_line(color="grey", linewidth = 0.5),
        axis.line.x = element_line(color="black", linewidth = 0.5),
        axis.line.y = element_line(color="black", linewidth = 0.5),
        legend.position='top',
        legend.title = element_blank(),
        legend.text = element_text(size = 26),
        axis.title.x = element_text(size = 26),
        axis.title.y = element_text(size = 26),
        axis.text.x=element_text(size=26, angle = 45, vjust=0.5),
        axis.text.y=element_text(size=26))+
  geom_vline(data = xnlines, aes(xintercept = expression), color = "black", linetype = "solid",linewidth=1.0)+
  geom_text_repel(data = xnlines, aes(x = expression, y = c(2,4), label = geneName), 
                  size = 8, nudge_x = 0, direction = "y", hjust = -0.05, vjust = -0.3,
                  segment.color = "darkred",   # Color of the connecting line
                  segment.size = 0.5,       # Thickness of the connecting line
                  segment.linetype = "solid",
                  max.overlaps=20,
                  force=3)


ggsave("XNlikevsALL_expression.pdf", plot = p, width = 5.5, height = 5, units = "in")

# stats of stability
wilcox.test(xgenestab$stability,stab$stability,alternative='greater')$p.value
wilcox.test(ngenestab$stability,stab$stability,alternative='greater')$p.value
wilcox.test(xgenestab$stability,ngenestab$stability,alternative='greater')$p.value

wilcox.test(xgenestab$stability,stab$stability,alternative='less')$p.value
wilcox.test(ngenestab$stability,stab$stability,alternative='less')$p.value
wilcox.test(xgenestab$stability,ngenestab$stability,alternative='less')$p.value


# stats of expression
wilcox.test(xgenestab$expression,stab$expression,alternative='greater')$p.value
wilcox.test(ngenestab$expression,stab$expression,alternative='greater')$p.value
wilcox.test(xgenestab$expression,ngenestab$expression,alternative='greater')$p.value


wilcox.test(xgenestab$expression,stab$expression,alternative='less')$p.value
wilcox.test(ngenestab$expression,stab$expression,alternative='less')$p.value
wilcox.test(xgenestab$expression,ngenestab$expression,alternative='less')$p.value




#############################
# append XN like at 3 pvals and semi-extractable 

setwd("/RBP_network")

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

add_gene_type<-function(df,genes) {
  
  temp<-strsplit(df$transcript,'_',fixed=T)
  
  tgeneid<-sapply(temp,'[[',6)
  
  df$gene_type<-''
  
  for (n in 1:length(tgeneid)) {
    
    tid<-tgeneid[n]
    
    df$gene_type[n]<-genes$gene_type[which(genes$gene_id==tid)]
  }
  
  return(df)
}

comb<-read.csv('XN_vs_all_pearson_r_network_NA0_k6.csv',header=T)

# add transcripts that not in network data in
xtemp<-read.csv('../pattern/k6XIST_pattern_matched_p05.csv',header=T)
xus<-setdiff(xtemp$seqName,comb$transcript)

ntemp<-read.csv('../pattern/k6NEAT1_pattern_matched_p05.csv',header=T)
nus<-setdiff(ntemp$seqName,comb$transcript)

combus<-unique(c(xus,nus))

notincld<-data.frame(transcript=combus,
                     XIST_r=rep(NA,times=length(combus)),
                     XIST_perct=rep(NA,times=length(combus)),
                     NEAT1_r=rep(NA,times=length(combus)),
                     NEAT1_perct=rep(NA,times=length(combus)))

comb<-rbind(comb,notincld)

stab<-read.table('combined_tpm_table_v47_biotype_length_stability_fraction_chromatin_association_01_22_25.tsv',header=T,sep='\t')

bkg<-readDNAStringSet('v47_filtered_ot1fixed_combined.fa')
bkglist<-names(bkg)
# 15293

# only keep the bkglist of transcript
stab<-stab[(stab$transcript_name %in% bkglist),]
# 15293


stab$stability<-(stab$K_bru6_1+stab$K_bru6_2)/(stab$K_bru0_1+stab$K_bru0_2+0.125)
stab$expression<-(stab$K_tot_1+stab$K_tot_2)/2


stab<-stab[,c('transcript_name','stability','expression')]

colnames(stab)<-c("transcript_name","Bruseq_stability","total_expression")

comb<-merge(comb,stab,by.x='transcript',by.y='transcript_name',all.x=T)

comb$Xsimi_p0.05<-'FALSE'
comb$Xsimi_p0.01<-'FALSE'
comb$Xsimi_p0.001<-'FALSE'

comb$Nsimi_p0.05<-'FALSE'
comb$Nsimi_p0.01<-'FALSE'
comb$Nsimi_p0.001<-'FALSE'

comb$semi_extract<-'FALSE'

xsimi<-read.csv('../pattern/k6XIST_pattern_matched_p05.csv',header=T)
comb$Xsimi_p0.05[comb$transcript %in% xsimi$seqName]<-'TRUE'

xsimi<-read.csv('../pattern/k6XIST_pattern_matched_p01.csv',header=T)
comb$Xsimi_p0.01[comb$transcript %in% xsimi$seqName]<-'TRUE'

xsimi<-read.csv('../pattern/k6XIST_pattern_matched_p001.csv',header=T)
comb$Xsimi_p0.001[comb$transcript %in% xsimi$seqName]<-'TRUE'

nsimi<-read.csv('../pattern/k6NEAT1_pattern_matched_p05.csv',header=T)
comb$Nsimi_p0.05[comb$transcript %in% nsimi$seqName]<-'TRUE'

nsimi<-read.csv('../pattern/k6NEAT1_pattern_matched_p01.csv',header=T)
comb$Nsimi_p0.01[comb$transcript %in% nsimi$seqName]<-'TRUE'

nsimi<-read.csv('../pattern/k6NEAT1_pattern_matched_p001.csv',header=T)
comb$Nsimi_p0.001[comb$transcript %in% nsimi$seqName]<-'TRUE'

semi<-read.csv('../semi_extractable/v47_semi-extractable_genes.csv',header=T)
comb$semi_extract[comb$transcript %in% semi$x]<-'TRUE'

comb<-add_gene_type(comb,genes)

write.csv(comb,'XN_rnetwork_stab_exp_pattern_semiext_gtype_k6.csv',row.names = F)

