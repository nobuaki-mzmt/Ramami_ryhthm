## Analysis on video experiments in R.amamianus
## N. Mizumoto 2017/07/03 initiate
## N. Mizumoto 2017/10/23 updated

## data
## 
dLD <- read.delim("clipboard",header=T)
dDD <- read.delim("clipboard",header=T)

# dLD: data of 24-3=21 individuals
# 1 (male) escaped , 3 (1 male, 2 females) did not show search activity after the flight day
# 4 (3 males, 1 female) individuals showed only 1 day search after the flight day (cannot rhythm analysis)
# chisq-periodogram: 16 (7 males, 9 females) individuals
# friedman analysis: 21 individuals

# DDD: data of 12 individuals
# 2 (1 male, 1 female) individuals showed only 1 day search after the flight day (cannot rhythm analysis)
# chisq-periodogram: 10 (5 males, 5 females) individuals
# friedman analysis: 12 individuals

## packages
library(MASS)
library(PMCMR) #https://cran.r-project.org/web/packages/PMCMR/vignettes/PMCMR.pdf

## function
se  <-  function(x){
  y  <-  x[!is.na(x)]  #  remove  the  missing  values
  sqrt(var(as.vector(y))/length(y))
}

## main

##################
## test for rhythmicity

## LD dataset
da <- dLD
unique(dLD$set)

anal_set <- 1

## 最初のD→Lから4サイクル分に着目
par(mfrow=c(4,2))
cycles <- 5
Range <- 10:30

## LD plot
resID = resP = resPvalue <- NULL
for(sex in c("M","F")){
  for(iter in 1:2){
    d1 <-  da[da$set==anal_set & da$sex==sex & da$rep==iter,]
    if(length(d1[,1])==0){next}
    minD <- min(d1$hour[d1$LD=="D"])
    par(pin=c(cycles-1,1))
    plot(0, type="n", ann=F, axes=F, xlim=c(0,minD+12+24*cycles+1),ylim=c(0,3600), xaxs="i")
    for(i in 1:(cycles+1)){
      delay <- minD+(i-1)*24
      polygon(c(delay, delay, 12+delay, 12+delay),c(3600,0,0,3600), density=30, angle=45, col="grey")
    }
    par(new=T)
    time <- 1:(minD+12+24*cycles-1)+0.5
    plot(time, d1$nsearch[1:length(time)], xlim=c(0,minD+12+24*cycles+1),ylim=c(0,3600),
         xlab="Time after lighting (hours)", ylab="search time (min)", main=paste("set", anal_set, sex, iter),
         pch=19, cex=0, xaxs="i", axes=F, type="h", lwd=3)
    axis(1, at = seq(minD, minD+24*cycles+12, 6), labels=c(12,18,rep(c(0,6,12,18),cycles), 0))
    axis(2, at = seq(0, 3600, 600), las=1)
    box()
    abline(v=minD+12 ,col=2,lty=2)
    abline(v=minD+12+24*cycles,col=2,lty=2)
    
    Analysis <- d1$nsearch
    P <- Range
    Qp5per = Qp = rep(0,length(Range))
    dpg <- na.omit(Analysis[(minD+12):(minD+12+24*cycles-1)])
    
    for(j in 1:length(Range)){
      rownum <- floor(length(dpg)/P[j])
      rhythm.tab <- matrix(dpg[1:(P[j]*rownum)],ncol=P[j],nrow=rownum,byrow=T)
      y <- rep(0,P[j])
      for(i in 1:P[j]){
        y[i] <- mean(rhythm.tab[,i])
      }
      ymean <- mean(y)
      Ap <- (sum((y-ymean)^2)/P[j])^0.5
      Sp <- sum((y-ymean)^2)/P[j]
      xmean <- mean(dpg)
      Sx <- sum( (dpg - xmean)^2 ) / length(dpg)
      Qp[j] <- length(dpg) * Sp / Sx
      Qp5per[j] <- qchisq(0.95, P[j]-1)
    }
    
    delta <- Qp - Qp5per
    Pvalue <- 1-pchisq(Qp,(P-1))	# Qp は基本的に自由度P-1のカイ二乗分布を示す → リズムの有無の優位性の検定が可能
    par(pin=c(1,1))
    #plot(P,delta,type="l")
    plot(P,Qp,type="l", ylim=c(0,90), las=1, axes=F)
    axis(1)
    axis(2, at=c(0,20,40,60,80), las=1)
    par(new=T)
    plot(P,Qp5per,type="l", axes=F, ann=F, ylim=c(0,90), col=2, lty=2)
    box()
    print(paste("set", anal_set, sex, iter))
    print(Pvalue)
    print(tapply(d1$nsearch, d1$funcday, sum))
    print(paste("max delta",round(max(delta),3)))
    print(paste("period", P[which(delta==max(delta))] ) )
  }
}


## DD plot

unique(dDD$set)
da <- dDD
anal_set <- 5

## 最初のD→Lから4サイクル分に着目
par(mfrow=c(4,2))
cycles <- 5
Range <- 10:30

for(sex in c("M","F")){
  for(iter in 1:2){
    d1 <-  da[da$set==anal_set & da$sex==sex & da$rep==iter,]
    if(length(d1[,1])==0){next}
    minD <- min(d1$hour[d1$time==19])
    maxD <- max(d1$hour)
    par(pin=c(4,1))
    plot(0, type="n", ann=F, axes=F, xlim=c(-1,maxD+1),ylim=c(0,3600), xaxs="i")
    polygon(c(-1, -1, maxD+1, maxD+1),c(3600,0,0,3600), density=30, angle=45, col="grey")
    par(new=T)
    time <- 0:(maxD-1)+0.5
    plot(time, d1$nsearch[1:length(time)], xlim=c(-1,maxD+1),ylim=c(0,3600),
         xlab="Time after the begining of the experiment (hours)", ylab="search time (min)", main=paste("set", anal_set, sex, iter),
         pch=19, cex=0, xaxs="i", axes=F, type="h", lwd=3)
    axis(1, at = seq(0, maxD, 6))
    axis(2, at = seq(0, 3600, 600), las=1)
    box()
    abline(v=minD+12,col=2,lty=2)
    abline(v=length(time),col=2,lty=2)
    
    Analysis <- d1$nsearch
    P <- Range
    Qp5per = Qp = rep(0,length(Range))
    dpg <- na.omit(Analysis[(minD+12):length(time)])
    
    for(j in 1:length(Range)){
      rownum <- floor(length(dpg)/P[j])
      rhythm.tab <- matrix(dpg[1:(P[j]*rownum)],ncol=P[j],nrow=rownum,byrow=T)
      y <- rep(0,P[j])
      for(i in 1:P[j]){
        y[i] <- mean(rhythm.tab[,i])
      }
      ymean <- mean(y)
      Ap <- (sum((y-ymean)^2)/P[j])^0.5
      Sp <- sum((y-ymean)^2)/P[j]
      xmean <- mean(dpg)
      Sx <- sum( (dpg - xmean)^2 ) / length(dpg)
      Qp[j] <- length(dpg) * Sp / Sx
      Qp5per[j] <- qchisq(0.95, P[j]-1)
    }
    
    delta <- Qp - Qp5per
    Pvalue <- 1-pchisq(Qp,(P-1))	# Qp は基本的に自由度P-1のカイ二乗分布を示す → リズムの有無の優位性の検定が可能
    par(pin=c(1,1))
    #plot(P,delta,type="l")
    plot(P,Qp,type="l", ylim=c(0,90), las=1, axes=F)
    axis(1)
    axis(2, at=c(0,20,40,60,80), las=1)
    par(new=T)
    plot(P,Qp5per,type="l", axes=F, ann=F, ylim=c(0,90), col=2, lty=2)
    box()
    print(paste("set", anal_set, sex, iter))
    print(Pvalue)
    print(tapply(d1$nsearch, d1$funcday, sum))
    print(paste("max delta",round(max(delta),3)))
    print(paste("period", P[which(delta==max(delta))] ) )
  }
}


## Comparison search activity between conditions
## LD
da <- dLD[dLD$funcday>0,]

## ビデオ観察での各個体の各時間の平均探索時間の個体間で平均
search_ind_mean <- tapply(da$nsearch, da[,c("id","time")], mean)
search_mean <- apply(search_ind_mean, 2, mean)[c(7:24,1:6)]
search_se <- apply(search_ind_mean, 2, se)[c(7:24,1:6)]

friedman.test(search_ind_mean)
#Friedman rank sum test
#data:  search_ind_mean
#Friedman chi-squared = 146.47, df = 23, p-value < 2.2e-16

posthoc.friedman.nemenyi.test((search_ind_mean))  #library(PMCMR)
#12	a #11	ab #14	abc #13	abcd #7	abcde #8	abcde #9	abcde #10	abcde
#15	abcde #16	abcde #5	bcde #21	bcde #23	bcde #24	bcde #1	cde
#6	cde #17	cde #18	cde #19	cde #20	cde #2	de #3	de #22	de #4	e

par(mfrow=c(1,1), pin=c(4,4))
Range <- 0.425
plot(0,  type="n", axes=F, ann=F, ylim=c(0,Range), xlim=c(0,24))
polygon(c(-1,-1,0,0),c(Range,0,0,Range), density=30, angle=45, col="grey")
polygon(c(12,12,24,24),c(Range,0,0,Range), density=30, angle=45, col="grey")
par(new=T)
plot(1:24-0.5, search_mean, xlim=c(0,24), ylim=c(0,RangeVideo), type="o",
     axes=F, pch=20, xlab="time", ylab="search time (seconds)")
arrows(1:24-0.5, search_mean+search_se, 1:24-0.5, search_mean-search_se,
       code=3, angle=90, length=0.02)
axis(1, at = seq(0,24,4), labels=seq(0,24,4))
axis(2, las=1)

search_ind_sum<- tapply(da$nsearch, da[,c("id","time")], sum)
search_sum <- apply(search_ind_sum, 2, sum)[c(7:24,1:6)]
plot( search_sum / sum(search_sum) )
sum( (search_sum / sum(search_sum))[5:8] )

## DD
da <- dDD[dDD$funcday>0,]

## ビデオ観察での各個体の各時間の平均探索時間の個体間で平均
search_ind_mean <- tapply(da$nsearch, da[,c("id","time")], mean)
search_mean <- apply(search_ind_mean, 2, mean)[c(7:24,1:6)]
search_se <- apply(search_ind_mean, 2, se)[c(7:24,1:6)]

friedman.test(search_ind_mean)
#Friedman rank sum test
#data:  search_ind_mean
#Friedman chi-squared = 30.927, df = 23, p-value = 0.1246

par(mfrow=c(1,1), pin=c(4,4))
Range <- 0.425
plot(0,  type="n", axes=F, ann=F, ylim=c(0,Range), xlim=c(0,24))
polygon(c(0,0,24,24),c(Range,0,0,Range), density=30, angle=45, col="grey")
par(new=T)
plot(1:24-0.5, search_mean, xlim=c(0,24), ylim=c(0,RangeVideo), type="o",
     axes=F, pch=20, xlab="time", ylab="search time (seconds)")
arrows(1:24-0.5, search_mean+search_se, 1:24-0.5, search_mean-search_se,
       code=3, angle=90, length=0.02)
axis(1, at = seq(0,24,4), labels=seq(0,24,4))
axis(2, las=1)




