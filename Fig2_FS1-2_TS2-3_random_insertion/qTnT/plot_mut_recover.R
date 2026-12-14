# plot results
setwd("/qTnT/k6_mut20")


library(ggplot2)
library(data.table)
library(dplyr)
library(tidyr)

# read in the files 112
files <- list.files(
  path        = ".", 
  pattern     = "_recover_percentage\\.csv$", 
  full.names  = FALSE
)


if (exists('comb')) {rm(comb)}

for (f in files) {
  
  temp<-fread(f,header=T)
  
  qtnt<-gsub('XISTrB1_|NEAT1chk12_|XISTint13_','',f)
  qtnt<-gsub('_recover_percentage.csv','',qtnt)
  
  temp$qtnt<-qtnt
  
  temp$pool_id<-NULL
  temp$insert_pos<-NULL
  
  # set 0 to NA if there is no hit for ovhit
  # start and end diff is NA to begin with
  # recover_perct and interoverunion keep 0 as 0
  temp$ovhit_count[which(temp$ovhit_count==0)]<-NA
  temp$ovhit_count_0.05[which(temp$ovhit_count_0.05==0)]<-NA
  temp$ovhit_count_0.01[which(temp$ovhit_count_0.01==0)]<-NA
  temp$ovhit_count_0.001[which(temp$ovhit_count_0.001==0)]<-NA
  
  if (exists('comb')) {
    comb<-rbindlist(list(comb,temp),fill=F)
  } else {
    comb<-temp
  }
  
}

rm(temp)


xheaders <- c('XISTint1','XISTrA','XISTrF','XISTint2','XISTrB1','XISTint3','XISTrB2',
              'XISTint4','XISTint5','XISTrD','XISTint6','XISTint7','XISTint8','XISTint9',
              'XISTrE','XISTint10','XISTint11','XISTint12','XISTint13','XISTint14') 

nheaders<-paste0('NEAT1chk',c(1:22))
mheaders<-paste0('MALAT1chk',c(1:9))

xnm<-c(xheaders,nheaders,mheaders)

# calculate mean for each query_id for each pval
# and total number that is >0 for each query_id and each pval

df_summary<- comb %>%
  group_by(query_id,qtnt) %>%
  summarise(across(starts_with('recover_pert'),
            list(mean=~mean(.x, na.rm=TRUE),
                 count_gt0=~sum(.x>0,na.rm=T)),
            .names='{.col}_{.fn}'),
            across(starts_with(c('ovhit_count','interovunion')),
                   ~ mean(.x, na.rm=TRUE),
                   .names='{.col}_mean'),
            across(starts_with(c('start_diff','end_diff')),
                  ~ median(.x, na.rm=TRUE),
                  .names='{.col}_median'),
            .groups = "drop"
  ) %>%
  mutate(query_id=factor(query_id,levels=xnm)) %>%
  arrange(query_id,qtnt)


write.csv(df_summary,'../k6_mut20_allstats_mean_qtnt.csv',row.names = F)





##################### plot
setwd("/qTnT")
library(ggplot2)
library(scales)
library(dplyr)
library(tidyr)

comb<-read.csv('k6_mut20_allstats_mean_qtnt.csv',header=T)

comb$qtnt<-gsub('0.9_','0.90_',comb$qtnt)
comb$qtnt<-gsub('0\\.9$','0\\.90',comb$qtnt)

comb$query_id<-factor(comb$query_id,levels=c('XISTrB1','NEAT1chk12','XISTint13'))
comb$qtnt<-factor(comb$qtnt,levels=c('qT0.90_nT0.90','qT0.90_nT0.93','qT0.90_nT0.96','qT0.90_nT0.99',
                                     'qT0.93_nT0.90','qT0.93_nT0.93','qT0.93_nT0.96','qT0.93_nT0.99',
                                     'qT0.96_nT0.90','qT0.96_nT0.93','qT0.96_nT0.96','qT0.96_nT0.99',
                                     'qT0.99_nT0.90','qT0.99_nT0.93','qT0.99_nT0.96','qT0.99_nT0.99'))




orgplot<-function(df,newname) {
  
  colnames(df)[3:6]<-c('nofilter','p0.05','p0.01','p0.001')
  df_l<-pivot_longer(df,-c(query_id,qtnt),names_to = 'filter',values_to = newname)
  
  df_l$qtnt<-factor(df_l$qtnt,levels=c('qT0.90_nT0.90','qT0.90_nT0.93','qT0.90_nT0.96','qT0.90_nT0.99',
                                       'qT0.93_nT0.90','qT0.93_nT0.93','qT0.93_nT0.96','qT0.93_nT0.99',
                                       'qT0.96_nT0.90','qT0.96_nT0.93','qT0.96_nT0.96','qT0.96_nT0.99',
                                       'qT0.99_nT0.90','qT0.99_nT0.93','qT0.99_nT0.96','qT0.99_nT0.99'))
  df_l$filter<-factor(df_l$filter,levels=c('nofilter','p0.05','p0.01','p0.001'))
  
  return(df_l)
}


combperct<-orgplot(comb[,c(1,2,3,5,7,9)],'recover_perct_mean')
combcount<-orgplot(comb[,c(1,2,4,6,8,10)],'recover_count_gt0')
combovhit<-orgplot(comb[,c(1,2,11:14)],'hit_number_mean')
combiou<-orgplot(comb[,c(1,2,15:18)],'intersect_over_union_mean')
combstart<-orgplot(comb[,c(1,2,19:22)],'start_error_median')
combend<-orgplot(comb[,c(1,2,23:26)],'end_error_median')


combperct<-combperct[which(combperct$filter=='p0.05'),]
p<-ggplot(data=combperct,aes(x=qtnt,y=recover_perct_mean,color=query_id))+
  geom_point(aes(group = qtnt,color=query_id),size=8,alpha=0.8)+
  coord_cartesian(ylim=c(0,100))+
  scale_y_continuous(breaks = seq(from=0, to=100, by=20))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust=0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "mean recover%")+
  scale_color_manual(values = c("#A376A2","#E9762B","#0D4715"))

pdf('K6_mut20_point_recover_perct.pdf',width=15,height=12)
plot(p)
dev.off()


combcount<-combcount[which(combcount$filter=='p0.05'),]
p<-ggplot(data=combcount,aes(x=qtnt,y=recover_count_gt0/10,color=query_id))+
  geom_point(aes(group = qtnt,color=query_id),size=8,alpha=0.8)+
  coord_cartesian(ylim=c(0,100))+
  scale_y_continuous(breaks = seq(from=0, to=100, by=20))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust=0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "recover%>0 num")+
  scale_color_manual(values = c("#A376A2","#E9762B","#0D4715"))

pdf('K6_mut20_point_recover_gt0.pdf',width=15,height=12)
plot(p)
dev.off()




combovhit<-combovhit[which(combovhit$filter=='p0.05'),]
range(combovhit$hit_number_mean,na.rm=T)

p<-ggplot(data=combovhit,aes(x=qtnt,y=hit_number_mean,color=query_id))+
  geom_point(aes(group = qtnt,color=query_id),size=8,alpha=0.8)+
  coord_cartesian(ylim=c(1,2.1))+
  scale_y_continuous(breaks = seq(from=1, to=2, by=0.5))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust = 0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "mean hit num")+
  scale_color_manual(values = c("#A376A2","#E9762B","#0D4715"))

pdf('K6_mut20_point_hit_number.pdf',width=15,height=12)
plot(p)
dev.off()


combiou<-combiou[which(combiou$filter=='p0.05'),]
range(combiou$intersect_over_union_mean,na.rm=T)

p<-ggplot(data=combiou,aes(x=qtnt,y=intersect_over_union_mean,color=query_id))+
  geom_point(aes(group = qtnt,color=query_id),size=8,alpha=0.8)+
  coord_cartesian(ylim=c(0,1))+
  scale_y_continuous(breaks = seq(from=0, to=1, by=0.2))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust=0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "mean iou")+
  scale_color_manual(values = c("#A376A2","#E9762B","#0D4715"))

pdf('K6_mut20_point_intersectoverunion.pdf',width=15,height=12)
plot(p)
dev.off()


combstart<-combstart[which(combstart$filter=='p0.05'),]
range(combstart$start_error_median,na.rm=T)


p<-ggplot(data=combstart,aes(x=qtnt,y=start_error_median,color=query_id))+
  geom_point(aes(group = qtnt,color=query_id),size=8,alpha=0.8)+
  coord_cartesian(ylim=c(-700,270))+
  scale_y_continuous(breaks = seq(from=-600, to=200, by=200))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust=0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "median start err")+
  scale_color_manual(values = c("#A376A2","#E9762B","#0D4715"))

pdf('K6_mut20_point_start_error.pdf',width=15,height=12)
plot(p)
dev.off()

combend<-combend[which(combend$filter=='p0.05'),]
range(combend$end_error_median,na.rm=T)

p<-ggplot(data=combend,aes(x=qtnt,y=end_error_median,color=query_id))+
  geom_point(aes(group = qtnt,color=query_id),size=8,alpha=0.8)+
  coord_cartesian(ylim=c(-300,200))+
  scale_y_continuous(breaks = seq(from=-200, to=200, by=200))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust=0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "median end err")+
  scale_color_manual(values = c("#A376A2","#E9762B","#0D4715"))

pdf('K6_mut20_point_end_error.pdf',width=15,height=12)
plot(p)
dev.off()


