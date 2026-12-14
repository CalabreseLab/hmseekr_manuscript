
###################################
# wilcox test for XN similar ones against all unspliced
setwd("/mononucshuffle")
library(dplyr)
networkr<-read.csv('XN_vs_all_pearson_r_network_NA0_k6.csv',header=T)

xlike<-read.csv('./XIST_pattern_matched_p05_s1.csv',header=T)
xlike<-read.csv('./XIST_pattern_matched_p05_s2.csv',header=T)
xlike<-read.csv('./XIST_pattern_matched_p05_s3.csv',header=T)


xgene<-xlike$seqName[grepl('unspliced',xlike$seqName)]


xdist<-networkr$XIST_r[networkr$transcript %in% xgene]


xplot<-data.frame(rval=c(xdist,networkr$XIST_r),
                  grp=c(rep('XISTlike',times=length(xdist)),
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


ggsave("Xlikevsall_pearson_network_density_k6_s3.pdf", plot = p, width = 5.5, height = 5, units = "in")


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

p_one_sided <- if (estimate > 0) {
  p_two_sided / 2
} else {
  1 - p_two_sided / 2
}
p_one_sided
# 0.2753034
# 0.4452935
# 0.29652




