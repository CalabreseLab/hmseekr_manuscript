# plot results
setwd("/compare_SEEKR/mut20_500_250")
setwd("/compare_SEEKR/mut20_1000_250")
setwd("/compare_SEEKR/mut20_100_50")

library(ggplot2)
library(data.table)
library(dplyr)
library(tidyr)

# read in the files 112
files <- list.files(
  path        = ".", 
  pattern     = "_recover_percentage_SEEKR\\.csv$", 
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


write.csv(df_summary,'../XNM_k6_allstats_mean_SEEKR_1000_250.csv',row.names = F)





##################### plot
setwd("/compare_SEEKR")
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)

hm<-read.csv('XNM_k6_allstats_mean_mut20.csv',header=T)
hm$group<-'hmSEEKR'
# remove no filter columns as SEEKR does not have those
hm<-hm[,c(1,4:9,11:13,15:17,19:21,23:26)]


seekr1000<-read.csv('XNM_k6_allstats_mean_SEEKR_1000_250.csv',header=T)
seekr1000$group<-'SEEKR1000'

seekr500<-read.csv('XNM_k6_allstats_mean_SEEKR_500_250.csv',header=T)
seekr500$group<-'SEEKR500'


seekr100<-read.csv('XNM_k6_allstats_mean_SEEKR_100_50.csv',header=T)
seekr100$group<-'SEEKR100'



sum(colnames(hm)!=colnames(seekr1000))

comb<-rbind(hm,seekr1000,seekr500,seekr100)


rand_summary<- comb %>%
  group_by(group) %>%
  summarise(across(starts_with(c('recover_pert','ovhit_count','start_diff','end_diff','interovunion')),
                   ~ median(.x, na.rm=TRUE)))

write.csv(rand_summary,'XNM_k6_allstats_mutation_median_SEEKR.csv',row.names = F)


orgplot<-function(df,newname) {
  
  colnames(df)[2:4]<-c('p0.05','p0.01','p0.001')
  df_l<-pivot_longer(df,-c(query_id,group),names_to = 'filter',values_to = newname)
  
  df_l$group<-factor(df_l$group,levels=c('hmSEEKR','SEEKR1000','SEEKR500','SEEKR501','SEEKR100'))
  df_l$filter<-factor(df_l$filter,levels=c('p0.05','p0.01','p0.001'))
  
  return(df_l)
}


combperct<-orgplot(comb[,c(1,2,4,6,20)],'recover_perct_mean')
combcount<-orgplot(comb[,c(1,3,5,7,20)],'recover_count_gt0')
combovhit<-orgplot(comb[,c(1,8:10,20)],'hit_number_mean')
combiou<-orgplot(comb[,c(1,11:13,20)],'intersect_over_union_mean')
combstart<-orgplot(comb[,c(1,14:16,20)],'start_error_median')
combend<-orgplot(comb[,c(1,17:19,20)],'end_error_median')


p<-ggplot(data=combperct,aes(x=group,y=recover_perct_mean,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         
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
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust=0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "mean recover%")+
  scale_fill_manual(values = c("#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_recover_perct_SEEKR.pdf',width=6,height=12)
plot(p)
dev.off()



p<-ggplot(data=combcount,aes(x=group,y=recover_count_gt0/10,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),        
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
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust=0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "recover%>0 num")+
  scale_fill_manual(values = c("#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_recover_gt0_SEEKR.pdf',width=6,height=12)
plot(p)
dev.off()


range(combovhit$hit_number_mean,na.rm=T)

p<-ggplot(data=combovhit,aes(x=group,y=hit_number_mean,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
  coord_cartesian(ylim=c(1,25))+
  scale_y_continuous(breaks = seq(from=0, to=25, by=10))+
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
  labs(y = "mean hit num")+
  scale_fill_manual(values = c("#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_hit_number_SEEKR.pdf',width=6,height=12)
plot(p)
dev.off()



range(combiou$intersect_over_union_mean,na.rm=T)

p<-ggplot(data=combiou,aes(x=group,y=intersect_over_union_mean,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),        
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
    axis.text.x=element_text(size=60,color='black',angle=90,hjust=1,vjust=0.5),
    axis.text.y=element_text(size=60,color='black'),
    axis.title.x=element_blank(),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 60)
  ) +
  labs(y = "mean iou")+
  scale_fill_manual(values = c("#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_intersectoverunion_SEEKR.pdf',width=6,height=12)
plot(p)
dev.off()



range(combstart$start_error_median,na.rm=T)


p<-ggplot(data=combstart,aes(x=group,y=start_error_median,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),        
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
  coord_cartesian(ylim=c(-500,700))+
  scale_y_continuous(breaks = seq(from=-400, to=700, by=200))+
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
  scale_fill_manual(values = c("#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_start_error_SEEKR.pdf',width=6,height=12)
plot(p)
dev.off()


range(combend$end_error_median,na.rm=T)

p<-ggplot(data=combend,aes(x=group,y=end_error_median,fill=filter))+
  geom_boxplot(aes(group = interaction(group, filter)),         
               position = position_dodge2(width = 0.75, preserve = "single"),
               outlier.shape = 19) +
  coord_cartesian(ylim=c(-600,700))+
  scale_y_continuous(breaks = seq(from=-600, to=600, by=200))+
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
  scale_fill_manual(values = c("#90c277","#FEB21C","#006199"))

pdf('K6_boxplot_end_error_SEEKR.pdf',width=6,height=12)
plot(p)
dev.off()


