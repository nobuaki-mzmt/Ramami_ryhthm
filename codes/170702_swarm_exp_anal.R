## Analysis on swarm experiments in R.amamianus
## N. Mizumoto 2017/07/02 initiate

## data
d <- read.delim("clipboard",header=T)

## packages
library(MASS)
library(PMCMR) #https://cran.r-project.org/web/packages/PMCMR/vignettes/PMCMR.pdf

## function
se  <-  function(x){
  y  <-  x[!is.na(x)]  #  remove  the  missing  values
  sqrt(var(as.vector(y))/length(y))
}

roundUp <- function(x) ceiling(x/10)*10


## main

# とりあえず全データ可視化
Colony <- unique(d$colony)
Rep <- unique(d$rep)

## type1: 縦に並べる
dcol <- d[d$colony==12,]
TotalMax <- tapply(dcol$total, dcol$rep, max)
dRep <- unique(dcol$rep)
par(mfrow=c(6,length(dRep)), pin=c(2,1))
for(j in 2:7){
  df <- dcol[dcol$day==j,]
  for(i in dRep){
    data <- df[df$rep==i,]
    if(length(data[,1])==0){next;}
    plot(0,  type="n", axes=F, ann=F, ylim=c(0,TotalMax[i]*1.1), xlim=c(0,24))
    polygon(c(0,0,7,7),c(TotalMax[i],0,0,TotalMax[i])*1.1, density=30, angle=45, col="grey")
    polygon(c(19,19,24,24),c(TotalMax[i],0,0,TotalMax[i])*1.1, density=30, angle=45, col="grey")
    par(new=T)
    plot(total~time, data=data,  type="o", pch=19,
      ylim=c(0,TotalMax[i]*1.1), xlim=c(0,24))
  }
}

## type2: 横に伸ばす
colony <- 13
dcol <- d[d$colony==colony,]
TotalMax <- tapply(dcol$total, dcol$rep, max)
dRep <- unique(dcol$rep)
par(mfrow=c(4,1), pin=c(8,1))
for(i in dRep){
  Range <- roundUp(TotalMax[i]+10)
  data <- dcol[dcol$rep==i,]
  hour <- data$time + (data$day-2)*24
  plot(0,  type="n", axes=F, ann=F, ylim=c(0,Range), xlim=c(4,142), xaxs="i")
  polygon(c(5,5,7,7),c(Range,0,0,Range), density=30, angle=45, col="grey")
  for(h in 1:5){
    unit <- (19+(h-1)*24)
    polygon(c(unit,unit,unit+12,unit+12),c(Range,0,0,Range), density=30, angle=45, col="grey")
  }
  polygon(c(139,139,141,141),c(Range,0,0,Range), density=30, angle=45, col="grey")
  par(new=T)
  plot(hour, data$total, type="o", pch=19, axes=F, xaxs="i",
       ylim=c(0,Range), xlim=c(4,142),
       ylab="Num of individuals", xlab="Time until light (hour)", main=paste("colony",colony,"rep",i))
  axis(1, at = seq(1,140,6), label=rep(c(18,0,6,12),6))
  if(TotalMax[i]<20){ axis(2, at = seq(0, Range, 10))} else {
    axis(2, at = seq(0, Range, 20))}
  box()
}

## 様々な値の取り出し

tapply(d$total,d$case,sum)
tapply(d$male,d$case,sum)
tapply(d$total,d$case,max)/tapply(d$total,d$case,sum)
L <- length(levels(d$case))

# 30%以上の個体が飛んだタイミングを群飛として抜き出し
case = day = timing = prop <- NULL
for(i in 1:L){
  data <- d[d$case == levels(d$case)[i],]
  total <- data$total
  MaxPoint <- which(total == max(total))
  if(total[MaxPoint]/sum(total) < 0.3){next;}
  day <- c(day,data$day[MaxPoint])
  case <- c(case,levels(d$case)[i])
  timing <- c(timing,data$time[MaxPoint])
  prop <- c(prop,total[MaxPoint]/sum(total))
}
for(i in 1:L){
  data <- d[d$case == levels(d$case)[i],]
  total <- data$total
  SecondPoint <- which(total == sort(total,decreasing=TRUE)[2])
  if(total[SecondPoint]/sum(total) < 0.3){next;}
  case <- c(case,levels(d$case)[i])
  day <- c(day,data$day[MaxPoint])
  timing <- c(timing,data$time[SecondPoint])
  prop <- c(prop,total[SecondPoint]/sum(total))
}
data <- data.frame(case, day, timing, prop)

# 群飛タイミングのヒストグラム
par(pin=c(3,3),mfrow=c(1,2))
Range <- 0.425
plot(0,  type="n", axes=F, ann=F, ylim=c(0,Range), xlim=c(7,31))
polygon(c(6,6,7,7),c(Range,0,0,Range), density=30, angle=45, col="grey")
polygon(c(19,19,31,31),c(Range,0,0,Range), density=30, angle=45, col="grey")
par(new=T)
truehist(data$timing, axes=F, xlim=c(7,31), ylim=c(0,Range), breaks=0:24, prob=T,
         xlab="time from light (hours)", ylab = "frequency of swarmming flight occurrence",
         las=1, col="#86c0fa")
axis(1, at = seq(7,31,3), labels=seq(0,24,3))
axis(2, las=1)

# 全ての飛翔個体のヒストグラム
for_hist <- apply(tapply(d$total,d[,c(3,6)],sum),2,sum)
hist_data <- NULL
for(i in 1:11){ hist_data <- c(hist_data, rep(i+8,for_hist[i])) }
Range <- 0.425
plot(0,  type="n", axes=F, ann=F, ylim=c(0,Range), xlim=c(7,31))
polygon(c(6,6,7,7),c(Range,0,0,Range), density=30, angle=45, col="grey")
polygon(c(19,19,31,31),c(Range,0,0,Range), density=30, angle=45, col="grey")
par(new=T)
truehist(hist_data, axes=F, xlim=c(7,31), ylim=c(0,Range), breaks=0:24, prob=T,
         xlab="time from light (hours)", ylab = "prop of individuals in flight",
         las=1, col="#86c0fa")
axis(1, at = seq(7,31,3), labels=seq(0,24,3))
axis(2, las=1)

# 各ケースでの各時間の飛翔個体の合計をplot
case_sum <- tapply(d$total,d[,c(6,3)],sum)
case_sum_mean <- apply(case_sum, 1, mean)
case_sum_se <- apply(case_sum, 1, se)
time <- 9:19
Range <- 60
plot(0,  type="n", axes=F, ann=F, ylim=c(0,Range), xlim=c(7,31))
polygon(c(6,6,7,7),c(Range,0,0,Range), density=30, angle=45, col="grey")
polygon(c(19,19,31,31),c(Range,0,0,Range), density=30, angle=45, col="grey")
par(new=T)
plot(time, case_sum_mean, xlim=c(7,31), ylim=c(0,60), pch=19, las=1,axes=F,
     xlab="time from light (hours)", ylab = "num of individuals in flight")
arrows(time, case_sum_mean-case_sum_se, time, case_sum_mean+case_sum_se, code=3, angle=90, length=0.05)
axis(1, at = seq(7,31,3), labels=seq(0,24,3))
axis(2, las=1)


# 飛翔個体の時間差の比較(Friedman-Test)

friedman.test(t(case_sum))
#Friedman rank sum test
#data:  t(case_sum)
#Friedman chi-squared = 87.773, df = 10, p-value = 1.479e-14

posthoc.friedman.nemenyi.test(t(case_sum))  #library(PMCMR)

#Pairwise comparisons using Nemenyi multiple comparison test	
#with q approximation for unreplicated blocked data 
#       9       10      11      12      13      14      15      16      17      18     
#10 0.72212 -       -       -       -       -       -       -       -       -      
#11 0.04062 0.95052 -       -       -       -       -       -       -       -      
#12 0.01842 0.86886 1.00000 -       -       -       -       -       -       -      
#13 0.04652 0.96004 1.00000 1.00000 -       -       -       -       -       -      
#14 0.05672 0.97170 1.00000 1.00000 1.00000 -       -       -       -       -      
#15 0.97791 0.99990 0.61671 0.44436 0.64771 0.69301 -       -       -       -      
#16 0.99999 0.35649 0.00657 0.00255 0.00775 0.00989 0.80229 -       -       -      
#17 1.00000 0.47512 0.01254 0.00511 0.01465 0.01842 0.88761 1.00000 -       -      
#18 0.99301 0.10508 0.00069 0.00023 0.00084 0.00111 0.42921 0.99998 0.99976 -      
#19 0.99499 0.11788 0.00084 0.00028 0.00101 0.00134 0.45967 0.99999 0.99986 1.00000

#9bc, 10abc, 11a, 12a, 13a, 14ab, 15abc, 16c, 17c, 18c, 19c






## 同調の強さと個体数の関係
L <- length(levels(d$case))
Max = AroundMax = Total <- rep(0,L)
for(i in 1:L){
  data <- d[d$case == levels(d$case)[i],]
  total <- data$total
  Max[i] <- max(total)
  MaxPoint <- which(total == max(total))
  AroundMax[i] <- sum( total[(MaxPoint-1):(MaxPoint+1)] )
  Total[i] <- sum(total)
}
par(mfrow=c(1,1),pin=c(3,3))
plot(Total, Max/Total)
plot(Total, AroundMax/Total)



##
head(d)
tapply(d$male, d$colony, sum)
tapply(d$female, d$colony, sum)

sexratio <- read.table("clipboard", header=T)
#アークサインルート変換
mean(sexratio$male / (sexratio$male + sexratio$female))
se(sexratio$male / (sexratio$male + sexratio$female))
# 0.4690 ± 0.0156 (se)
MaleRatio <- asin(sqrt(sexratio$male / (sexratio$male + sexratio$female)))
t.test(MaleRatio, mu=pi/4)


################################
################################

## 群飛の時間とビデオの時間を合わせてみる
da <- read.delim("clipboard",header=T)
da <- na.omit(da)
da <- da[da$funcday>0,]

## ビデオ観察での各個体の各時間の平均探索時間の個体間で平均
search_ind_mean <- tapply(da$nsearch, da[,c("id","time")], mean)
search_mean <- apply(search_ind_mean, 2, mean)[c(7:24,1:6)]
search_se <- apply(search_ind_mean, 2, se)[c(7:24,1:6)]
RangeVideo <- 900

## 群飛データ準備
# 30%以上の個体が飛んだタイミングを群飛として抜き出し
case = day = timing = prop <- NULL
for(i in 1:L){
  data <- d[d$case == levels(d$case)[i],]
  total <- data$total
  MaxPoint <- which(total == max(total))
  if(total[MaxPoint]/sum(total) < 0.3){next;}
  day <- c(day,data$day[MaxPoint])
  case <- c(case,levels(d$case)[i])
  timing <- c(timing,data$time[MaxPoint])
  prop <- c(prop,total[MaxPoint]/sum(total))
}
for(i in 1:L){
  data <- d[d$case == levels(d$case)[i],]
  total <- data$total
  SecondPoint <- which(total == sort(total,decreasing=TRUE)[2])
  if(total[SecondPoint]/sum(total) < 0.3){next;}
  case <- c(case,levels(d$case)[i])
  day <- c(day,data$day[MaxPoint])
  timing <- c(timing,data$time[SecondPoint])
  prop <- c(prop,total[SecondPoint]/sum(total))
}
data <- data.frame(case, day, timing, prop)


# 群飛タイミング
par(mfrow=c(1,1), pin=c(4,4))
Range <- 0.425
plot(0,  type="n", axes=F, ann=F, ylim=c(0,Range), xlim=c(0,24))
polygon(c(-1,-1,0,0),c(Range,0,0,Range), density=30, angle=45, col="grey")
polygon(c(12,12,24,24),c(Range,0,0,Range), density=30, angle=45, col="grey")
par(new=T)
truehist(data$timing-7, axes=F, xlim=c(0,24), ylim=c(0,Range), breaks=0:24, prob=T,
         xlab="time from light (hours)", ylab = "frequency of swarmming flight occurrence",
         las=1, col="#86c0fa")
axis(2, at = seq(0,0.4,0.1), las=1)
par(new=T)
plot(1:24-0.5, search_mean, xlim=c(0,24), ylim=c(0,RangeVideo), type="o",
     axes=F, ann=F, pch=20)
arrows(1:24-0.5, search_mean+search_se, 1:24-0.5, search_mean-search_se,
       code=3, angle=90, length=0.02)
axis(1, at = seq(0,24,4), labels=seq(0,24,4))
axis(4, las=1)
mtext("search time (min)", side = 4, line = 3)



