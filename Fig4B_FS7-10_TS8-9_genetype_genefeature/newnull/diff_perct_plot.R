# plot heatmap for percentage difference of transcripts and hits 
# for p0.05 p0.01 and p0.001
##################################################plot heatmap#####

setwd("/newnull")
library(dplyr)
library(tidyr)
library(circlize)
library(ComplexHeatmap)

df<-read.csv('XNM_null_comparisons.csv',header=T)

hitc<-data.frame(hit_p05=((df$new_hit_p05-df$old_hit_p05)*100/df$old_hit_p05),
                 hit_p01=((df$new_hit_p01-df$old_hit_p01)*100/df$old_hit_p01),
                 hit_p001=((df$new_hit_p001-df$old_hit_p001)*100/df$old_hit_p001)
)

trxc<-data.frame(trx_p05=((df$new_trx_p05-df$old_trx_p05)*100/df$old_trx_p05),
                 trx_p01=((df$new_trx_p01-df$old_trx_p01)*100/df$old_trx_p01),
                 trx_p001=((df$new_trx_p001-df$old_trx_p001)*100/df$old_trx_p001)
)


xheaders <- c('XISTint1','XISTrA','XISTrF','XISTint2','XISTrB1','XISTint3','XISTrB2',
              'XISTint4','XISTint5','XISTrD','XISTint6','XISTint7','XISTint8','XISTint9',
              'XISTrE','XISTint10','XISTint11','XISTint12','XISTint13','XISTint14') 

nheaders<-paste0('NEAT1chk',c(1:22))
mheaders<-paste0('MALAT1chk',c(1:9))

xnm<-c(xheaders,nheaders,mheaders)

sum(xnm!=df$query)


xnm_group<-gsub('chk.*|int.*|r.*','',xnm)
xnm_group<-factor(xnm_group,levels=c('XIST','NEAT1','MALAT1'))
gcat<-xnm_group


xnm_rname<-gsub('ISTint|IST|EAT1chk|ALAT1chk','',xnm)
rownames(hitc)<-xnm_rname
rownames(trxc)<-xnm_rname


hit_plot<-as.matrix(hitc)
trx_plot<-as.matrix(trxc)

hit_plot<-round(hit_plot,digits = 0)
trx_plot<-round(trx_plot,digits = 0)

range(hit_plot)
range(trx_plot)


# Define color function for the heatmap

hbreaks<-c(-100, 0, 500, 7700)
hlabels<-c("-100", "0", "500", "7700")

col_fun <- colorRamp2(
  breaks = hbreaks,
  colors = c('#73a2c6','white','#f4777f','#C81D25')
)



xnm<-Heatmap(
  hit_plot,
  name = "dif%\n",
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
    value <- hit_plot[i, j]
    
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


pdf('XNM_hit_nullswith_difperct_allps_k6.pdf',width=6.5,height=28)
draw(xnm,heatmap_legend_side = "right",padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()





xnm<-Heatmap(
  trx_plot,
  name = "dif%\n",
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
    value <- trx_plot[i, j]
    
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


pdf('XNM_transcript_nullswith_difperct_allps_k6.pdf',width=6.5,height=28)
draw(xnm,heatmap_legend_side = "right",padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()
