
## 170711 N. Mizumoto
library(deSolve)
library(fields)

##
k1 = k2 = 1

e <- exp(1)


A0list <- 10^seq(-1,1,length=201)
r <- 10^seq(-1,1,length=201)

Optimal <- rep(NA, length(r))
Optimal <- matrix(NA, nrow=length(r), ncol=length(A0list))

for(i in 1:length(r)){
for(j in 1:length(A0list)){

A0 <- A0list[j]
P <- A0*r[i]
N <- 1.5


At <- function(t) {A0*k2*P / ( (0.5*A0*k1 + k2*P)*e^(k2*P*t) - 0.5*A0*k1 )}

## 
SearchProp <- function(t, state, parameters) {
	with(as.list(c(state, parameters)), {
		dS <- -(k1*At(t) + k2*P)*S;
		dE <- k1*At(t)*S; 
		dD <- k2*P*S; 
		list(c(dS, dE, dD))
	})
}

times <- seq(0, 24, 0.1)
parameters <- c(k1=k1, k2=k2, P=P)
initial <- c(S=1, E=0, D=0)
out1 <- as.data.frame(ode(y = initial, times = times, func = SearchProp, parms = parameters, atol=10^-50))

#matplot(out1[,1], out1[,2:4], type="l")

Time <- out1[, 1]
ST <- out1[, 2]
ET <- out1[, 3]

if(N>2){ Encounter <- ET*(1-ST^N) / (1-ST) }
else { Encounter <- ET + (N-1)*ST*ET }

#plot(Time, Encounter, type="l", ylim=c(0,1))
Optimal[i,j] <- max(Time[which(Encounter == max(Encounter, na.rm=T))])
}
}

image.plot(r,A0list,Optimal, log="xy")
contour(r,A0list,Optimal, log="xy", add=T)
filled.contour(log10(r),log10(A0list),Optimal)



N <- 2 
P <- 1
A0 <- 1
times <- seq(0, 24, 0.1)
parameters <- c(k1=k1, k2=k2, P=P)
initial <- c(S=1, E=0, D=0)
out1 <- as.data.frame(ode(y = initial, times = times, func = SearchProp, parms = parameters, atol=10^-50))

Time <- out1[, 1]
ST <- out1[, 2]
ET <- out1[, 3]
if(N>=2){ Encounter <- ET*(1-ST^N) / (1-ST) } else { Encounter <- ET + (N-1)*ST*ET }
plot(Time, Encounter, type="l", ylim=c(0,1))


TI <- 1:24
TR <- 1

if(TI < TR){
	if(N>=2){ Encounter <- ET*(1-ST^N) / (1-ST) }
	else { Encounter <- ET + (N-1)*ST*ET }
} else {
	if(N>=2){ Encounter <- ET*(1-(ST*e^(-k2*P*(TI-TR)))^N) / (1-ST) }
	else { Encounter <- ET + ET*(N-1)*ST*e^(-k2*P*(TI-TR)) }
}

plot(Time, Encounter, type="l", ylim=c(0,1))



plot(r,Optimal, ylim=c(0,24))