
library(ggplot2)
library(tidyr)
library(dplyr)

df<-read.csv('genefeature_plot.csv',header=T)

query<-read.csv('queryGC.csv',header=T)


df$splice_sites_5<-df$splice_sites_5/df$total_hits
df$splice_sites_3<-df$splice_sites_3/df$total_hits
df$proximal_introns<-df$proximal_introns/df$total_hits
df$exons<-df$exons/df$total_hits
df$distal_introns<-df$distal_introns/df$total_hits
df$TSS<-df$TSS/df$total_hits
df$TES<-df$TES/df$total_hits
df$CDS<-df$CDS/df$total_hits
df$X5_UTR<-df$X5_UTR/df$total_hits
df$X3_UTR<-df$X3_UTR/df$total_hits

dfp<-df[,c(1:12,14)]

dfp05<-dfp[which(dfp$pval==0.05),]


dfp05l<-dfp05 %>%
  pivot_longer(cols=c(3:12),names_to = 'feature',values_to = 'hit_perct')


dfp05l$color<-"A"
dfp05l$color[which(dfp05l$GC_percentage>53)]<-"B"


p<-ggplot(data=dfp05l,aes(x=GC_percentage,y=hit_perct))+
  geom_smooth(data=dfp05l[which(dfp05l$GC_percentage>53),],method = 'lm',color='black',linewidth=2,alpha=0.5)+
  geom_point(aes(color=color),size=8,alpha=0.7)+
  facet_wrap(.~feature,scales = 'free_y')+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.position = 'none',
    axis.text.x=element_text(size=50,color='black',angle=45,hjust=1),
    axis.text.y=element_text(size=50,color='black'),
    axis.title.x=element_text(size=60),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 40)
  ) +
  scale_color_manual(values = c('#2f4f4f','#4f2f4f'))+
  labs(x = "Query GC%", y = "Feature overlap hit%")

pdf('Feature_hit_perct_all.pdf',width=24,height=15)
plot(p)
dev.off()


p<-ggplot(data=dfp05l[which(dfp05l$GC_percentage<53),],aes(x=GC_percentage,y=hit_perct))+
  geom_point(aes(color=color),size=8,alpha=0.7)+
  geom_smooth(method = 'lm',color='black',linewidth=2,alpha=0.5)+
  facet_wrap(.~feature,scales = 'free_y')+
  theme(
    panel.background=element_rect(fill='white'),
    panel.grid.major=element_line(color='grey',linewidth=0.3),
    legend.position = 'none',
    axis.text.x=element_text(size=50,color='black',angle=45,hjust=1),
    axis.text.y=element_text(size=50,color='black'),
    axis.title.x=element_text(size=60),
    axis.title.y=element_text(size=60,angle=90),
    strip.text = element_text(size = 40)
  ) +
  scale_color_manual(values = c('#2f4f4f','#4f2f4f'))+
  labs(x = "Query GC%", y = "Feature overlap hit%")

pdf('Feature_hit_perct_cut53.pdf',width=24,height=15)
plot(p)
dev.off()


df2<-dfp05l[which(dfp05l$GC_percentage<53),] %>%
  group_by(feature) %>%
  summarise(r=cor(GC_percentage,hit_perct,method='pearson'),
            p=cor.test(GC_percentage,hit_perct,method='pearson')$p.value)

df2<-df2 %>%
  left_join(query,by='feature')

cor.test(df2$r,df2$GC_percentage)

df2$adj.p<-p.adjust(df2$p,method = 'BH')

write.csv(df2,'feature_hit_pearson_medlowGC.csv',row.names = F)


df3<-dfp05l[which(dfp05l$GC_percentage>53),] %>%
  group_by(feature) %>%
  summarise(r=cor(GC_percentage,hit_perct,method='pearson'),
            p=cor.test(GC_percentage,hit_perct,method='pearson')$p.value)

df3<-df3 %>%
  left_join(query,by='feature')

cor.test(df3$r,df3$GC_percentage)

df3$adj.p<-p.adjust(df3$p,method = 'BH')

write.csv(df3,'feature_hit_pearson_highGC.csv',row.names = F)
