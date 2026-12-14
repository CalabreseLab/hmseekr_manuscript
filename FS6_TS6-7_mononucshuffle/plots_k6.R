
##############
# get the top5RBP list and plot whether they are sig or not
# for p 0.05 0.01 and 0.001
# plot XNM all together
###############################


setwd("/mononucshuffle")
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)

filelist<-dir(path='./',pattern='^XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s.*\\.csv$',full.names = F)

for (fname in filelist) {
  
  df<-read.csv(fname,header=T)
  
  df$group<-substr(df$query, 1, 1)
  df$group<-factor(df$group,levels=c('X','N','M'))
  
  gcat<-df$group
  
  dfrbp<-df[,c(1,3)]
  
  
  # Split the 'top5' column into multiple columns
  dfrbp <- dfrbp %>%
    mutate(top5_split = strsplit(as.character(top5RBP), ";")) %>%
    unnest_wider(top5_split, names_sep = "_") %>%
    replace(is.na(.), "")  # Replace NAs with empty strings
  
  # Rename columns to desired names
  colnames(dfrbp) <- c("query","top5RBP", "RBP1", "RBP2", "RBP3", "RBP4", "RBP5")
  
  dfrbp<-as.matrix(dfrbp[,c(3:7)])
  
  dfpval<-df[,c(1,4)]
  
  # Split the 'top5' column into multiple columns
  # use adjpval
  dfpval <- dfpval %>%
    mutate(pval_split = strsplit(as.character(top5RBP_adjpval), ";")) %>%
    unnest_wider(pval_split, names_sep = "_") %>%
    mutate(across(starts_with("pval_split"), ~ as.numeric(na_if(., "NA"))))  # Convert to numeric
  
  # Rename columns to desired names
  colnames(dfpval) <- c("query","top5RBP_pval", "pval1", "pval2", "pval3", "pval4", "pval5")
  
  dfpval<-as.data.frame(dfpval)
  
  dfpval$query<-gsub('IST|ISTint|EAT1chk|ALAT1chk','',dfpval$query)
  
  rownames(dfpval)<-dfpval$query
  
  dfpval<-as.matrix(dfpval[,c(3:7)])
  
  
  ###############
  # set min pval
  xsmall<-1e-310
  
  col_fun <- function(x) {
    
    ifelse(x > log10(0.05),
           "white",
           # If it is ≤ 0.05, we interpolate from 0 to 0.05
           circlize::colorRamp2(breaks = c(log10(xsmall), log10(0.05)),
                                colors = c("#be131f", "#fbd5d8"))(x))
  }
  
  dfpval[which(dfpval<(xsmall))]<-xsmall
  dfpvallog10<-log10(dfpval)
  
  # Create the heatmap with p-values and label blocks with RBP names
  xht<-Heatmap(
    dfpvallog10,
    name = "adj_p\n",
    col = col_fun,  
    show_heatmap_legend = TRUE,  # Hide legend since it's binary
    cluster_rows = FALSE,         # Disable clustering if not needed
    cluster_columns = FALSE,
    show_column_names = FALSE,
    row_names_side = "left",
    column_names_gp = gpar(fontsize = 30),
    row_names_gp = gpar(fontsize = 30, fontface = 3),
    row_split = gcat,
    row_gap = unit(15, "mm"),
    row_title = NULL,
    heatmap_legend_param = list(
      at = c(log10(xsmall), log10(0.05)),              
      labels = c("0", "0.05"),
      border = "black",
      labels_gp = gpar(fontsize = 30),
      title_gp = gpar(fontsize = 30),
      legend_direction = "vertical",
      legend_height = unit(10, "cm"),
      grid_width = unit(1, "cm")
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      value <- dfpvallog10[i, j]
      
      # Set fill color based on col_fun, cap values above 0.05 as white
      fill_color <- ifelse(is.na(value), "white", col_fun(value))
      
      # Draw the rectangle with the appropriate fill color
      grid.rect(x, y, width, height, gp = gpar(fill = fill_color, col = "#e0e0e0", lwd = 3))
      
      # Add RBP label in each cell, skip label for NA values
      if (!is.na(value)) {
        grid.text(dfrbp[i, j], x, y, gp = gpar(fontsize = 30))
      }
    }
  )
  
  fp<-gsub('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_','',fname)
  fp<-gsub('.csv','',fp,fixed=T)
  
  pdf(paste0('XNM_top5RBPs_heatmap_unsplice_',fp,'.pdf'),width=15,height=28)
  draw(xht,heatmap_legend_side = "right",padding = unit(c(3, 3, 3, 3), "mm"))
  dev.off()
  
}



###################################
# plot total hit counts for XNM all together

setwd("/mononucshuffle")
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)

t05<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s1.csv',header=T)
t01<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s2.csv',header=T)
t001<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s3.csv',header=T)

sum(t05$query!=t01$query)
sum(t05$query!=t001$query)

comb<-data.frame(query=t05$query,
                 p0.05=t05$hit_totalcount,
                 p0.01=t01$hit_totalcount,
                 p0.001=t001$hit_totalcount)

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


pdf('XNM_totalcount_heatmap_unsplice_allshuffle.pdf',width=9,height=28)
draw(xnm,heatmap_legend_side = "right",padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()

###################################
# plot total transcript counts for XNM all together

setwd("/mononucshuffle")
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)

t05<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s1.csv',header=T)
t01<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s2.csv',header=T)
t001<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s3.csv',header=T)

sum(t05$query!=t01$query)
sum(t05$query!=t001$query)

comb<-data.frame(query=t05$query,
                 p0.05=t05$transcript_totalcount,
                 p0.01=t01$transcript_totalcount,
                 p0.001=t001$transcript_totalcount)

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


pdf('XNM_transcript_totalcount_heatmap_unsplice_allshuffle.pdf',width=9,height=28)
draw(xnm,heatmap_legend_side = "right",padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()


##############################################################################
# plot the the median of RPKM(hit-control) for each query and each RBP
# get the median of the three shuffles of median of RPKM(hit-control) 
# calculate real data median of RPKM(hit-control) and divide over 
# median of median (above) of shuffle + real data median
# show this percentage in heatmap

setwd("/mononucshuffle")
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)
library(grid)

realdf<-read.csv('../top5RBP/XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_k6.csv',header=T)

s1<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s1.csv',header=T)
s2<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s2.csv',header=T)
s3<-read.csv('XNM_hmseekrhits_paired_unspliced_pval_CKnormed_p05_s3.csv',header=T)

realdf<-realdf[,c(1,3,7)]
s1<-s1[,c(1,3,7)]
s2<-s2[,c(1,3,7)]
s3<-s3[,c(1,3,7)]

# check if top5RBP are the same
which(realdf$top5RBP!=s1$top5RBP)
which(realdf$top5RBP!=s2$top5RBP)
which(realdf$top5RBP!=s3$top5RBP)

# convert the difmed string into 5 numbers saved in 5 new cols
realdf <- realdf %>%
  separate(
    col=top5RBP_difmed,
    into=paste0('RBP',1:5),
    sep=";",
    convert=TRUE
  )

s1 <- s1 %>%
  separate(
    col=top5RBP_difmed,
    into=paste0('RBP',1:5),
    sep=";",
    convert=TRUE
  )

s2 <- s2 %>%
  separate(
    col=top5RBP_difmed,
    into=paste0('RBP',1:5),
    sep=";",
    convert=TRUE
  )

s3 <- s3 %>%
  separate(
    col=top5RBP_difmed,
    into=paste0('RBP',1:5),
    sep=";",
    convert=TRUE
  )


smed<-data.frame(query=s1$query,
                 top5RBP=s1$top5RBP)

smed$RBP1med<-NA
smed$RBP2med<-NA
smed$RBP3med<-NA
smed$RBP4med<-NA
smed$RBP5med<-NA

for (n in 1:nrow(smed)) {
  smed$RBP1med[n]<-median(c(s1$RBP1[n],s2$RBP1[n],s3$RBP1[n]),na.rm=T)
  smed$RBP2med[n]<-median(c(s1$RBP2[n],s2$RBP2[n],s3$RBP2[n]),na.rm=T)
  smed$RBP3med[n]<-median(c(s1$RBP3[n],s2$RBP3[n],s3$RBP3[n]),na.rm=T)
  smed$RBP4med[n]<-median(c(s1$RBP4[n],s2$RBP4[n],s3$RBP4[n]),na.rm=T)
  smed$RBP5med[n]<-median(c(s1$RBP5[n],s2$RBP5[n],s3$RBP5[n]),na.rm=T)
}

write.csv(realdf,'XNM_hmseekrhits_paired_unspliced_med_p05_realdata.csv',row.names = F)
write.csv(smed,'XNM_hmseekrhits_paired_unspliced_med_p05_medacrossshuffles.csv',row.names = F)

# set negatives to 0 so that when taking the percentage
# if real data is 0 it returns 0
# if shuffle data is 0 it returns 1
# if both are 0 returns NA

realdf<- realdf %>%
  mutate(across(3:7, ~ ifelse(!(is.na(.x)) & .x <0, 0, .x)))

smed<-smed %>%
  mutate(across(3:7, ~ ifelse(!is.na(.x) & .x<0,0,.x)))

fc<-realdf[,c(3:7)]/(smed[,c(3:7)]+realdf[,c(3:7)])

fc$query<-realdf$query
fc$top5RBP<-realdf$top5RBP

fc<-fc[,c(6,7,1:5)]

write.csv(fc,'XNM_hmseekrhits_paired_unspliced_med_p05_percentage.csv',row.names = F)

##################### plot
# need realdf and smed data to label which RBP is NA because of no data
realplot<-as.matrix(realdf[,c(3:7)])
smedplot<-as.matrix(smed[,c(3:7)])

fc$group<-substr(fc$query, 1, 1)
fc$group<-factor(fc$group,levels=c('X','N','M'))

gcat<-fc$group

dfrbp<-fc[,c(1,2)]


# Split the 'top5' column into multiple columns
dfrbp <- dfrbp %>%
  mutate(top5_split = strsplit(as.character(top5RBP), ";")) %>%
  unnest_wider(top5_split, names_sep = "_") %>%
  replace(is.na(.), "")  # Replace NAs with empty strings

# Rename columns to desired names
colnames(dfrbp) <- c("query","top5RBP", "RBP1", "RBP2", "RBP3", "RBP4", "RBP5")

dfrbp<-as.matrix(dfrbp[,c(3:7)])



dffc<-fc[,c(1,3:7)]

dffc$query<-gsub('IST|ISTint|EAT1chk|ALAT1chk','',dffc$query)

rownames(dffc)<-dffc$query

dffc<-as.matrix(dffc[,c(2:6)])





###############
# set min max
range(dffc,na.rm=T)

# One continuous color function:
# white block | red log10 gradient | purple block
col_fun <- colorRamp2(
  breaks = c(0,0.5,1),
  colors = c('#73a2c6','white','#f4777f')
)

xht <- Heatmap(
  dffc,
  name = "perct\n",
  col = col_fun,
  na_col = "#dcdcdc",
  
  show_heatmap_legend = TRUE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  
  row_names_side = "left",
  column_names_gp = gpar(fontsize = 30),
  row_names_gp = gpar(fontsize = 30, fontface = 3),
  
  row_split = gcat,
  row_gap = unit(15, "mm"),
  row_title = NULL,
  
  heatmap_legend_param = list(
    at = c(0,0.5,1),
    labels = c("0","0.5","1"),
    border = "black",
    labels_gp = gpar(fontsize = 30),
    title_gp = gpar(fontsize = 30),
    legend_direction = "vertical",
    legend_height = unit(10, "cm"),
    grid_width = unit(1, "cm")
  ),
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    # `fill` already contains the color from col_fun or na_col
    grid.rect(
      x, y, width, height,
      gp = gpar(
        fill = fill,
        col = "#c7c7c7",
        lwd = 3
      )
    )
    
    # Add RBP label, except for NA in orignal realdf and smed 
    # so NA but with RBP labels are because of 
    # both realdata and shuffle difmed are negatives, set to 0
    if ((!is.na(realplot[i, j]) & (!is.na(smedplot[i,j])))) {
      grid.text(
        dfrbp[i, j],
        x, y,
        gp = gpar(fontsize = 30)
      )
    }
  }
)


pdf(paste0('XNM_top5RBPs_heatmap_unsplice_difmed.pdf'),width=15,height=28)
draw(xht,heatmap_legend_side = "right",padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()


