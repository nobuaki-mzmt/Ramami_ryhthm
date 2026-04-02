# ============================================================
# analysis.R
# Input:  
# Output: 
# Notes:  
# ============================================================

# packages ----
{
  library(dplyr)
  library(tidyr)
  
  library(car)
  library(lme4)
  library(multcomp)
}

# data
d <- read.csv("data_raw/shift_search.csv", header = TRUE)

df_plot <- d %>%
  group_by(hours, sex) %>%
  summarise(searching_rate = mean(search, na.rm = TRUE), .groups = "drop")

ld_regions <- data.frame(
  xmin = c( seq( 2,  98, 24), 102, seq(126, 197, 24), 198),
  xmax = c( seq(14, 102, 24), 102, 114, seq(138, 198, 24), 302),
  treatment = c(rep("Normal", 5), rep("Shifted", 4), rep("Constant", 1))
)
ld_regions$treatment <- factor(ld_regions$treatment, 
                               levels = c("Normal", "Shifted", "Constant"))
label_data <- df_plot %>%
  group_by(sex) %>%
  filter(hours == max(hours)) %>%
  ungroup()

seg_h <- 1.05
tex_h <- 1.09
ggplot() +
  geom_rect(
    data = ld_regions,
    aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill  = treatment),
    alpha = 0.22, show.legend = FALSE
  ) +
  scale_fill_manual(values = c( "Normal"   = "grey20", "Shifted"  = "#1A3A5A",
                                "Constant" = "#4A2C40")) +
  geom_text_repel( data = label_data,
    aes(x = hours, y = searching_rate, label = sex, color = sex),
    direction     = "y",
    nudge_x       = 5,
    segment.size  = 0.3,
    size          = 3.5,
    show.legend   = FALSE
  ) +
  annotate("segment", x = 2,   xend = 97,  y = seg_h, yend = seg_h, linewidth = 0.4, color = "grey20") +
  annotate("segment", x = 98,   xend = 102,  y = seg_h, yend = seg_h, linewidth = 0.4, color = "grey50") +
  annotate("segment", x = 103, xend = 102+24*4-2, y = seg_h, yend = seg_h, linewidth = 0.4, color = "#1A3A5A") +
  annotate("segment", x = 200, xend = 302, y = seg_h, yend = seg_h, linewidth = 0.4, color = "#4A2C40") +
  annotate("text",    x = 49,  y = tex_h, label = "Normal LD",   size = 3, color = "grey40") +
  annotate("text",    x = 100,  y = tex_h, label = "Lag",   size = 3, color = "grey40") +
  annotate("text",    x = 150, y = tex_h, label = "Shifted",     size = 3, color = "grey40") +
  annotate("text",    x = 250, y = tex_h, label = "Constant dark", size = 3, color = "grey40") +
  scale_color_manual(values = c("M" = "#185FA5", "F" = "#D4537E")) +
  geom_line(data = plot_data, 
            aes(x = hours, y = searching_rate, color = sex), 
            linewidth = 1) +
  scale_x_continuous(breaks = seq(0, 300, 24)) +
  scale_y_continuous(breaks = seq(0, 1, 0.5), labels = c(0, 0.5, 1)) +
  scale_color_manual(values = c("M" = "#185FA5", "F" = "#D4537E")) +
  
  labs(
    x = "Spend Time (h)", 
    y = "Searching Rate",
    fill = "Dark Period Type:",
    color = "Sex:"
  ) +
  theme_classic() +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    aspect.ratio = 1/2
  )


## analysis
df_LD <- d %>% filter(period == "LD")
df_LD_sum <- df_LD %>% 
  group_by(ind, time) %>%
  summarise(search_rate = mean(search, na.rm = T), .groups = "drop") %>%
  mutate(time = factor(time, levels = c(8, 12, 16, 20, 0, 4))) 

plot_separate <- function(df_plot, period = "regular"){
  p <- ggplot(df_plot, aes(x = as.factor(time), y = search_rate))
  if(period == "DD"){
    p <- p + annotate("rect", xmin = 0.5, xmax = 6.5,
                      ymin = 0, ymax = 0.5,
                      fill = "grey20", alpha = 0.3)
  } else{
    p <- p + annotate("rect",
                     xmin = 3.5, xmax = 6.5,   # factor positions for 20 and 0
                     ymin = -0, ymax = 0.5,
                     fill = "grey20", alpha = 0.3) +
      annotate("rect",
               xmin = 0.5, xmax = 0.5,   # wraps around: position 1 = "8" is still light
               ymin = -0, ymax = 0.5,
               fill = "grey20", alpha = 0.3)
  }
  p <- p +stat_summary(
      fun = mean,
      fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),  # -SE
      fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),  # +SE
      #fun.min = function(x) mean(x) - sd(x),  # -SE
      #fun.max = function(x) mean(x) + sd(x),  # +SE
      geom = "pointrange",
      size = 0.5,
      linewidth = 0.7) +
    scale_y_continuous(breaks = c(0, 0.5), labels = c(0,0.5))+
    labs(x = "Time of day (h)", y = "Searching rate") +
    theme_classic() +
    theme(aspect.ratio = 1)
}

p1 <- plot_separate(df_LD_sum)


df_shift <- d %>% filter(period == "shift")
df_shift_sum <- df_shift %>% 
  group_by(ind, time) %>%
  summarise(search_rate = mean(search, na.rm = T), .groups = "drop") %>%
  mutate(time = factor(time, levels = c(12, 16, 20, 0, 4, 8))) 
p2 <- plot_separate(df_shift_sum)


df_DD <- d %>% filter(period == "DD")
df_DD_sum <- df_DD %>% 
  group_by(ind, time) %>%
  summarise(search_rate = mean(search, na.rm = T), .groups = "drop") %>%
  mutate(time = factor(time, levels = c(12, 16, 20, 0, 4, 8))) 
p3 <- plot_separate(df_DD_sum, "DD")

library(patchwork)
p1+p2+p3



df_LD %>% group_by(time) %>% summarise(search = mean(search, na.rm = T))


time <- seq(8,28,4)
eachmean <- tapply(LD$search, LD[,c("ind","time")], mean, na.rm=T)
datamean <- apply (eachmean, 2, mean, na.rm=T)
datamean <- c(datamean[3:6],datamean[1:2])
datase <- apply (eachmean, 2, se)
datase<- c(datase[3:6],datase[1:2])
plot(0, type="n", xlim=c(6,30),ylim=c(0,0.4), ann=F, axes=F)
polygon(c(18,30,30,18),c(0,0,0.4,0.4), density=d2, angle=a2, col="grey")
par(new=T);plot(time,datamean,ylim=c(0,0.4),pch=20, xlim=c(6,30), ann=F, axes=F,cex=1.5)
arrows(time,datamean+datase,time,datamean-datase, angle=90, length=0.1, code=3)
axis(1,label=c(8,12,16,20,24,4), pos = 0, at = seq(8,28,4), adj = 0, col = 1)
axis(2, pos = 6, at = seq(0,0.4,0.1), adj = 0, col = 1,las=1)
head(LD)
LD$time <- as.factor(LD$time)
r <- glmer(onlysearch ~ time + sex + (1|colony/ind), family="binomial", data=LD,
           control = glmerControl(optimizer ='optimx', optCtrl=list(method='L-BFGS-B')))
Anova(r)
#Analysis of Deviance Table (Type II Wald chisquare tests)
#Response: onlysearch
#Chisq Df Pr(>Chisq)    
#  time 203.4379  5     <2e-16 ***
#  sex    1.8416  1     0.1748    
multicomparison<-glht(r,linfct=mcp(time="Tukey"))
summary(multicomparison)
# Linear Hypotheses:
#  Estimate Std. Error z value Pr(>|z|)    
#4 - 0 == 0    0.84189    0.41869   2.011    0.322    
#8 - 0 == 0    0.93429    0.41278   2.263    0.199    
#12 - 0 == 0   3.42641    0.37271   9.193   <0.001 ***
# 16 - 0 == 0   2.30995    0.37743   6.120   <0.001 ***
#  20 - 0 == 0   0.56111    0.43450   1.291    0.779    
#8 - 4 == 0    0.09241    0.33610   0.275    1.000    
#12 - 4 == 0   2.58452    0.28186   9.170   <0.001 ***
#  16 - 4 == 0   1.46807    0.28940   5.073   <0.001 ***
#  20 - 4 == 0  -0.28078    0.36288  -0.774    0.970    
#12 - 8 == 0   2.49211    0.27258   9.143   <0.001 ***
#  16 - 8 == 0   1.37566    0.28047   4.905   <0.001 ***
#  20 - 8 == 0  -0.37319    0.35594  -1.048    0.895    
#16 - 12 == 0 -1.11646    0.20124  -5.548   <0.001 ***
#  20 - 12 == 0 -2.86530    0.30644  -9.350   <0.001 ***
#  20 - 16 == 0 -1.74885    0.31295  -5.588   <0.001 ***

##
shift <- d[d$period=="shift",]
eachmean <- tapply(shift$onlysearch, shift[,c("ind","time")], mean, na.rm=T)
datamean <- apply (eachmean, 2, mean, na.rm=T)
datamean <- c(datamean[4:6],datamean[1:3])
datase <- apply (eachmean, 2, se)
datase<- c(datase[4:6],datase[1:3])
plot(0, type="n", xlim=c(6,30),ylim=c(0,0.4), ann=F, axes=F)
polygon(c(18,30,30,18),c(0,0,0.4,0.4), density=d2, angle=a2, col="grey")
par(new=T);plot(time,datamean,ylim=c(0,0.4),pch=20, xlim=c(6,30), ann=F, axes=F,cex=1.5)
arrows(time,datamean+datase,time,datamean-datase, angle=90, length=0.1, code=3)
axis(1,label=c(12,16,20,24,4,8), pos = 0, at = seq(8,28,4), adj = 0, col = 1)
axis(2, pos = 6, at = seq(0,0.4,0.1), adj = 0, col = 1,las=1)
shift$time <- as.factor(shift$time)
r <- glmer(onlysearch ~ time + sex + (1|colony/ind), family="binomial", data=shift,
           control = glmerControl(optimizer ='optimx', optCtrl=list(method='L-BFGS-B')))
Anova(r)
#Analysis of Deviance Table (Type II Wald chisquare tests)
#Response: onlysearch
#Chisq Df Pr(>Chisq)    
#time 88.4891  5     <2e-16 ***
#  sex   0.0126  1     0.9106   
multicomparison<-glht(r,linfct=mcp(time="Tukey"))
summary(multicomparison)
#Linear Hypotheses:
#  Estimate Std. Error z value Pr(>|z|)    
#4 - 0 == 0     1.2377     0.5185   2.387   0.1487    
#8 - 0 == 0     0.3419     0.5888   0.581   0.9915    
#12 - 0 == 0    1.6411     0.5006   3.278   0.0121 *  
#  16 - 0 == 0    2.9720     0.4759   6.245   <0.001 ***
#  20 - 0 == 0    2.1901     0.4859   4.507   <0.001 ***
#  8 - 4 == 0    -0.8958     0.4620  -1.939   0.3586    
#12 - 4 == 0    0.4033     0.3421   1.179   0.8358    
#16 - 4 == 0    1.7343     0.3038   5.708   <0.001 ***
#  20 - 4 == 0    0.9524     0.3199   2.977   0.0313 *  
#  12 - 8 == 0    1.2991     0.4417   2.941   0.0349 *  
#  16 - 8 == 0    2.6300     0.4135   6.361   <0.001 ***
#  20 - 8 == 0    1.8482     0.4251   4.348   <0.001 ***
#  16 - 12 == 0   1.3309     0.2714   4.905   <0.001 ***
#  20 - 12 == 0   0.5491     0.2895   1.896   0.3843    
#20 - 16 == 0  -0.7818     0.2413  -3.241   0.0136 *  

##
DD <- d[d$period=="DD",]
eachmean <- tapply(DD$onlysearch, DD[,c("ind","time")], mean, na.rm=T)
datamean <- apply (eachmean, 2, mean, na.rm=T)
datamean <- c(datamean[4:6],datamean[1:3])
datase <- apply (eachmean, 2, se)
datase<- c(datase[4:6],datase[1:3])
plot(0, type="n", xlim=c(6,30),ylim=c(0,0.4), ann=F, axes=F)
polygon(c(6,30,30,6),c(0,0,0.4,0.4), density=d2, angle=a2, col="grey")
par(new=T);plot(time,datamean,ylim=c(0,0.4),pch=20, xlim=c(6,30), ann=F, axes=F,cex=1.5)
arrows(time,datamean+datase,time,datamean-datase, angle=90, length=0.1, code=3)
axis(1,label=c(12,16,20,24,4,8), pos = 0, at = seq(8,28,4), adj = 0, col = 1)
axis(2, pos = 6, at = seq(0,0.4,0.1), adj = 0, col = 1,las=1)
DD$time <- as.factor(DD$time)
r <- glmer(onlysearch ~ time + sex + (1|colony/ind), family="binomial", data=DD,
           control = glmerControl(optimizer ='optimx', optCtrl=list(method='L-BFGS-B')))
Anova(r)
#Analysis of Deviance Table (Type II Wald chisquare tests)
#Response: onlysearch
#Chisq Df Pr(>Chisq)  
#time 12.198  5    0.03217 *
#  sex   0.051  1    0.82133  
multicomparison<-glht(r,linfct=mcp(time="Tukey"))
summary(multicomparison)
#Linear Hypotheses:
#  Estimate Std. Error z value Pr(>|z|)  
#4 - 0 == 0     0.3144     0.3525   0.892   0.9480  
#8 - 0 == 0    -0.1685     0.3797  -0.444   0.9978  
#12 - 0 == 0   -0.5151     0.4094  -1.258   0.8060  
#16 - 0 == 0    0.6572     0.3379   1.945   0.3719  
#20 - 0 == 0    0.1814     0.3583   0.506   0.9959  
#8 - 4 == 0    -0.4829     0.3628  -1.331   0.7659  
#12 - 4 == 0   -0.8295     0.3939  -2.106   0.2818  
#16 - 4 == 0    0.3428     0.3185   1.076   0.8898  
#20 - 4 == 0   -0.1330     0.3403  -0.391   0.9988  
#12 - 8 == 0   -0.3466     0.4182  -0.829   0.9618  
#16 - 8 == 0    0.8257     0.3487   2.368   0.1661  
#20 - 8 == 0    0.3499     0.3684   0.950   0.9327  
#16 - 12 == 0   1.1723     0.3810   3.077   0.0252 *
#  20 - 12 == 0   0.6965     0.3990   1.746   0.4985  
#20 - 16 == 0  -0.4758     0.3251  -1.464   0.6852 


####
x <- rbind( table(d[d$hours==116,]$search), table(d[d$hours==120,]$search) )
chisq.test(x)
# X-squared = 6.3787, df = 1, p-value = 0.01155