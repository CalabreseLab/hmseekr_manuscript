# plot results
setwd("/k6/wt")
setwd("/k6/mut10")
setwd("/k6/mut20")
setwd("/k6/mut30")
setwd("/k6/mut40")
setwd("/k6/mut50")
setwd("/k6/indel")
setwd("/k6/rearr")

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
  group_by(query_id) %>%
  summarise(across(starts_with('recover_pert'),
            list(mean=~mean(.x, na.rm=TRUE),
                 count_gt0=~sum(.x>0,na.rm=T)),
            .names='{.col}_{.fn}'),
            across(starts_with(c('ovhit_count','interovunion')),
                   ~ mean(.x, na.rm=TRUE),
                   .names='{.col}_mean'),
            across(starts_with(c('start_diff','end_diff')),
                  ~ median(.x, na.rm=TRUE),
                  .names='{.col}_median')
  ) %>%
  mutate(query_id=factor(query_id,levels=xnm)) %>%
  arrange(query_id)


write.csv(df_summary,'../XNM_k6_allstats_mean_rearr.csv',row.names = F)





##################### plot
setwd("/k6")
library(ggplot2)
library(scales)

wt<-read.csv('XNM_k6_allstats_mean_wt.csv',header=T)
wt$group<-'WT'

mut10<-read.csv('XNM_k6_allstats_mean_mut10.csv',header=T)
sum(wt$query_id!=mut10$query_id)
mut10$group<-'mut10%'

mut20<-read.csv('XNM_k6_allstats_mean_mut20.csv',header=T)
sum(wt$query_id!=mut20$query_id)
mut20$group<-'mut20%'

mut30<-read.csv('XNM_k6_allstats_mean_mut30.csv',header=T)
sum(wt$query_id!=mut30$query_id)
mut30$group<-'mut30%'

mut40<-read.csv('XNM_k6_allstats_mean_mut40.csv',header=T)
sum(wt$query_id!=mut40$query_id)
mut40$group<-'mut40%'

mut50<-read.csv('XNM_k6_allstats_mean_mut50.csv',header=T)
sum(wt$query_id!=mut50$query_id)
mut50$group<-'mut50%'

indel<-read.csv('XNM_k6_allstats_mean_indel.csv',header=T)
sum(wt$query_id!=indel$query_id)
indel$group<-'indel30%'

rearr<-read.csv('XNM_k6_allstats_mean_rearr.csv',header=T)
sum(wt$query_id!=rearr$query_id)
rearr$group<-'rearr'

comb<-rbind(wt,mut10,mut20,mut30,mut40,mut50,indel,rearr)


comb$group<-factor(comb$group,levels=c('WT','mut10%','mut20%','mut30%','mut40%','mut50%','indel30%','rearr'))


rand_summary<- comb %>%
  group_by(group) %>%
  summarise(across(starts_with(c('recover_pert','ovhit_count','start_diff','end_diff','interovunion')),
                   ~ median(.x, na.rm=TRUE)))

write.csv(rand_summary,'XNM_k6_allstats_mutation_median.csv',row.names = F)


orgplot<-function(df,newname) {
  
  colnames(df)[2:5]<-c('nofilter','p0.05','p0.01','p0.001')
  df_l<-pivot_longer(df,-c(query_id,group),names_to = 'filter',values_to = newname)
  
  df_l$group<-factor(df_l$group,levels=c('WT','mut10%','mut20%','mut30%','mut40%','mut50%','indel30%','rearr'))
  df_l$filter<-factor(df_l$filter,levels=c('nofilter','p0.05','p0.01','p0.001'))
  
  return(df_l)
}


combperct<-orgplot(comb[,c(1,2,4,6,8,26)],'recover_perct_mean')
combcount<-orgplot(comb[,c(1,3,5,7,9,26)],'recover_count_gt0')
combovhit<-orgplot(comb[,c(1,10:13,26)],'hit_number_mean')
combiou<-orgplot(comb[,c(1,14:17,26)],'intersect_over_union_mean')
combstart<-orgplot(comb[,c(1,18:21,26)],'start_error_median')
combend<-orgplot(comb[,c(1,22:25,26)],'end_error_median')


p<-ggplot(data=combperct,aes(x=group,y=recover_perct_mean,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         # key!
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
  coord_cartesian(ylim=c(0,100))+
  scale_y_continuous(breaks = seq(from=0, to=100, by=20))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=30),
    legend.text=element_text(size=30),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=45,hjust=1),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_text(size=60),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(x = "Queries", y = "mean recover%")+
  scale_fill_manual(values = c("#EB5353","#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_recover_perct.pdf',width=14,height=12)
plot(p)
dev.off()



p<-ggplot(data=combcount,aes(x=group,y=recover_count_gt0/10,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         # key!
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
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
    axis.text.x=element_text(size=60,color='black',angle=45,hjust=1),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_text(size=60),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(x = "Queries", y = "recover%>0 num")+
  scale_fill_manual(values = c("#EB5353","#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_recover_gt0.pdf',width=14,height=12)
plot(p)
dev.off()


range(combovhit$hit_number_mean,na.rm=T)

p<-ggplot(data=combovhit,aes(x=group,y=hit_number_mean,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         # key!
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
  coord_cartesian(ylim=c(1,2.2))+
  scale_y_continuous(breaks = seq(from=1, to=2, by=1))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=45,hjust=1),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_text(size=60),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(x = "Queries", y = "mean hit num")+
  scale_fill_manual(values = c("#EB5353","#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_hit_number.pdf',width=14,height=12)
plot(p)
dev.off()



range(combiou$intersect_over_union_mean,na.rm=T)

p<-ggplot(data=combiou,aes(x=group,y=intersect_over_union_mean,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         # key!
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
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
    axis.text.x=element_text(size=60,color='black',angle=45,hjust=1),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_text(size=60),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(x = "Queries", y = "mean iou")+
  scale_fill_manual(values = c("#EB5353","#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_intersectoverunion.pdf',width=14,height=12)
plot(p)
dev.off()



range(combstart$start_error_median,na.rm=T)


p<-ggplot(data=combstart,aes(x=group,y=start_error_median,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         # key!
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
  coord_cartesian(ylim=c(-1100,1800))+
  scale_y_continuous(
    trans = pseudo_log_trans(sigma = 20),
    breaks = c( -500, -200, -50, 0, 50, 200, 500, 1500)
  )+
  #scale_y_continuous(breaks = seq(from=-1000, to=1800, by=500))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=45,hjust=1),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_text(size=60),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(x = "Queries", y = "median start err")+
  scale_fill_manual(values = c("#EB5353","#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_start_error.pdf',width=14,height=12)
plot(p)
dev.off()


range(combend$end_error_median,na.rm=T)

p<-ggplot(data=combend,aes(x=group,y=end_error_median,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         # key!
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
  coord_cartesian(ylim=c(-1000,2500))+
  scale_y_continuous(
    trans = pseudo_log_trans(sigma = 20),
    breaks = c( -500, -200, -50, 0, 50, 200, 500, 1500)
  )+
  #scale_y_continuous(breaks = seq(from=-500, to=1000, by=500))+
  scale_x_discrete()+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.key.height = unit(1,'line'),
    legend.key.width  = unit(1,'line'),
    legend.title = element_text(size=60),
    legend.text=element_text(size=60),
    legend.position = 'none',
    axis.text.x=element_text(size=60,color='black',angle=45,hjust=1),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_text(size=60),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(x = "Queries", y = "median end err")+
  scale_fill_manual(values = c("#EB5353","#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_end_error.pdf',width=14,height=12)
plot(p)
dev.off()


