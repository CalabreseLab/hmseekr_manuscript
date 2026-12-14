# count XNM hits and transcript numbers

setwd("/seqstosummary")


#########################################
# unspliced
##########################################

###################################
# normalize bams with control p 0.05
###################################

library(dplyr)
library(ggplot2)
library(tidyr)
library(data.table)


hitfiles<-list.files(path = './newnullhits/', pattern = "^tsc_condE_newpool_unspliced_.*_viterbi_seekr\\.txt$", full.names = FALSE)



hitcount<-as.data.frame(matrix(nrow=51,ncol=3))
xheaders <- c('XISTint1','XISTrA','XISTrF','XISTint2','XISTrB1','XISTint3','XISTrB2',
              'XISTint4','XISTint5','XISTrD','XISTint6','XISTint7','XISTint8','XISTint9',
              'XISTrE','XISTint10','XISTint11','XISTint12','XISTint13','XISTint14') 

nheaders<-paste0('NEAT1chk',c(1:22))
mheaders<-paste0('MALAT1chk',c(1:9))

xnm<-c(xheaders,nheaders,mheaders)

rownames(hitcount)<-xnm

colnames(hitcount)<-c('p0.05','p0.01','p0.001')

txpcount<-hitcount

for (n in 1:length(hitfiles)) {
  
  hfile<-hitfiles[n]
  filepath<-paste0('./newnullhits/',hfile)
  hitdata <- read.table(filepath, sep='\t', header=T)
  
  chunk<-gsub('_6_viterbi_seekr.txt','',hfile)
  chunk<-gsub('tsc_condE_newpool_unspliced_','',chunk)
  # which row to store the stat
  rp<-which(xnm==chunk)
  
  
  #########################################
  # filter the comb data
  # only filter on the score not score_ck
  # only filter on seekr p val score of hits not the control
  comb_fl<-hitdata[which(hitdata$seekr_pval<0.05),]
  
  if (nrow(comb_fl)>0) {
    
    hitcount[rp,1]<-nrow(comb_fl)
    
    txpcount[rp,1]<-length(unique(comb_fl$seqName))
    
  } else {
    hitcount[rp,1]<-0
    txpcount[rp,1]<-0
  }
  
  comb_fl<-hitdata[which(hitdata$seekr_pval<0.01),]
  
  if (nrow(comb_fl)>0) {
    
    hitcount[rp,2]<-nrow(comb_fl)
    
    txpcount[rp,2]<-length(unique(comb_fl$seqName))
    
  } else {
    hitcount[rp,2]<-0
    txpcount[rp,2]<-0
  }
  
  comb_fl<-hitdata[which(hitdata$seekr_pval<0.001),]
  
  if (nrow(comb_fl)>0) {
    
    hitcount[rp,3]<-nrow(comb_fl)
    
    txpcount[rp,3]<-length(unique(comb_fl$seqName))
    
  } else {
    hitcount[rp,3]<-0
    txpcount[rp,3]<-0
  }
  
}

write.csv(hitcount,'XNM_hmseekrhits_paired_unspliced_ncount_newnull_k6.csv')
write.csv(txpcount,'XNM_hmseekrhits_paired_unspliced_transcript_count_newnull_k6.csv')



###################################
# plot total hit counts for XNM all together

setwd("/newnull")
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)

comb<-read.csv('XNM_hmseekrhits_paired_unspliced_ncount_newnull_k6.csv',header=T)

colnames(comb)[1]<-'query'

comb$group<-substr(comb$query, 1, 1)

comb$query<-gsub('IST|ISTint|EAT1chk|ALAT1chk','',comb$query)

xheaders <- c('X1','XrA','XrF','X2','XrB1','X3','XrB2',
              'X4','X5','XrD','X6','X7','X8','X9',
              'XrE','X10','X11','X12','X13','X14') 

nheaders<-paste0('N',c(1:22))
mheaders<-paste0('M',c(1:9))

xnm<-c(xheaders,nheaders,mheaders)

comb_plot<- comb %>% 
  mutate(query=factor(query,levels=xnm)) %>%
  arrange(query)

comb_plot$group<-factor(comb_plot$group,levels=c('X','N','M'))
gcat<-comb_plot$group
comb_plot$group<-NULL

combdata<-as.matrix(comb_plot[,c(2:4)])

range(combdata)

rownames(combdata)<-comb_plot$query

hbreaks<-c(0, 2000, 20000, 200000)
hlabels<-c('0', '2,000', '20,000', '200,000')

col_fun <- colorRamp2(
  breaks = hbreaks,
  colors = c("white","#90c277","#FFD65A","#F93827")
)


# Create the heatmap with p-values and label blocks with RBP names
xnm<-Heatmap(
  combdata,
  name = "totalhits\n",
  col = col_fun,  
  show_heatmap_legend = TRUE,  # Hide legend since it's binary
  cluster_rows = FALSE,         # Disable clustering if not needed
  cluster_columns = FALSE,
  show_column_names = FALSE,
  column_names_side = "top",
  row_names_side = "left",
  column_names_gp = gpar(fontsize = 30),
  column_names_rot = 0,
  column_names_centered = TRUE,
  row_names_gp = gpar(fontsize = 30,fontface = 3),
  row_split = gcat,
  row_gap = unit(15, "mm"),
  row_title = NULL,
  heatmap_legend_param = list(
    at = hbreaks,              
    labels = hlabels,
    border = "black",
    labels_gp = gpar(fontsize = 30),
    title_gp = gpar(fontsize = 30),
    legend_direction = "vertical",
    legend_height = unit(10, "cm"),
    grid_width = unit(1, "cm")
  ),
  cell_fun = function(j, i, x, y, width, height, fill) {
    value <- combdata[i, j]
    
    # Set fill color based on col_fun, cap values above 0.05 as white
    fill_color <- col_fun(value)
    
    # Draw the rectangle with the appropriate fill color
    grid.rect(x, y, width, height, gp = gpar(fill = fill_color, col = "#e0e0e0", lwd = 3))
    
    # Add RBP label in each cell, skip label for NA values
    if (!is.na(value)) {
      label <- prettyNum(value, big.mark = ",", scientific = FALSE, preserve.width = "none")
      grid.text(label, x, y, gp = gpar(fontsize = 30))
    }
  }
)


pdf('XNM_totalcount_heatmap_unsplice_newnull_k6.pdf',width=9,height=28)
draw(xnm,heatmap_legend_side = "right",padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()

###################################
# plot total transcript counts for XNM all together

setwd("/newnull")
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)

comb<-read.csv('XNM_hmseekrhits_paired_unspliced_transcript_count_newnull_k6.csv',header=T)

colnames(comb)[1]<-'query'

comb$group<-substr(comb$query, 1, 1)

comb$query<-gsub('IST|ISTint|EAT1chk|ALAT1chk','',comb$query)

xheaders <- c('X1','XrA','XrF','X2','XrB1','X3','XrB2',
              'X4','X5','XrD','X6','X7','X8','X9',
              'XrE','X10','X11','X12','X13','X14') 

nheaders<-paste0('N',c(1:22))
mheaders<-paste0('M',c(1:9))

xnm<-c(xheaders,nheaders,mheaders)

comb_plot<- comb %>% 
  mutate(query=factor(query,levels=xnm)) %>%
  arrange(query)

comb_plot$group<-factor(comb_plot$group,levels=c('X','N','M'))
gcat<-comb_plot$group
comb_plot$group<-NULL

combdata<-as.matrix(comb_plot[,c(2:4)])

range(combdata)

rownames(combdata)<-comb_plot$query

hbreaks<-c(0, 1000, 3000, 6000)
hlabels<-c('0', '1,000', '3,000', '6,000')

col_fun <- colorRamp2(
  breaks = hbreaks,
  colors = c("white","#90c277","#FFD65A","#F93827")
)


# Create the heatmap with p-values and label blocks with RBP names
xnm<-Heatmap(
  combdata,
  name = "totalhits\n",
  col = col_fun,  
  show_heatmap_legend = TRUE,  # Hide legend since it's binary
  cluster_rows = FALSE,         # Disable clustering if not needed
  cluster_columns = FALSE,
  show_column_names = FALSE,
  column_names_side = "top",
  row_names_side = "left",
  column_names_gp = gpar(fontsize = 30),
  column_names_rot = 0,
  column_names_centered = TRUE,
  row_names_gp = gpar(fontsize = 30,fontface = 3),
  row_split = gcat,
  row_gap = unit(15, "mm"),
  row_title = NULL,
  heatmap_legend_param = list(
    at = hbreaks,              
    labels = hlabels,
    border = "black",
    labels_gp = gpar(fontsize = 30),
    title_gp = gpar(fontsize = 30),
    legend_direction = "vertical",
    legend_height = unit(10, "cm"),
    grid_width = unit(1, "cm")
  ),
  cell_fun = function(j, i, x, y, width, height, fill) {
    value <- combdata[i, j]
    
    # Set fill color based on col_fun, cap values above 0.05 as white
    fill_color <- col_fun(value)
    
    # Draw the rectangle with the appropriate fill color
    grid.rect(x, y, width, height, gp = gpar(fill = fill_color, col = "#e0e0e0", lwd = 3))
    
    # Add RBP label in each cell, skip label for NA values
    if (!is.na(value)) {
      label <- prettyNum(value, big.mark = ",", scientific = FALSE, preserve.width = "none")
      grid.text(label, x, y, gp = gpar(fontsize = 30))
    }
  }
)


pdf('XNM_transcript_totalcount_heatmap_unsplice_newnull_k6.pdf',width=9,height=28)
draw(xnm,heatmap_legend_side = "right",padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()

