
#Eq. 2a.
AlphaT <- function(birth.rate, death.rate, time){
    beta.t <- BetaT(birth.rate=birth.rate, death.rate=death.rate, time=time)
    alpha.t <- (death.rate/birth.rate) * beta.t
    return(alpha.t)
}

#Eq. 2b.
BetaT <- function(birth.rate, death.rate, time){
    net.diver.rate <- birth.rate - death.rate
    exprt <- exp(net.diver.rate * time)
    beta.t <- (exprt - 1) / (exprt - (death.rate/birth.rate))
    return(beta.t)
}


#Eq. 1a.
ProbNt0 <- function(birth.rate, death.rate, time, crown=TRUE){
    if(crown == TRUE){
        a <- 2
    }else{
        a <- 1
    }
    p0 <- AlphaT(birth.rate=birth.rate, death.rate=death.rate, time=time) ^ a
    return(p0)
}


#Eq. 1b.
ProbNtK <- function(){
    #Not sure this is necessary.
}


#Eq. 5.
NtAnalytical <- function(birth.rate, death.rate, time, crown=TRUE){
    if(crown == TRUE){
        a <- 2
    }else{
        a <- 1
    }
    alpha.t <- AlphaT(birth.rate=birth.rate, death.rate=death.rate, time=time)
    expected.size <- (a*exp((birth.rate-death.rate) * t)) / 1 - ProbNt0(birth.rate=birth.rate, death.rate=death.rate, time=time, crown=crown)
    return(expected.size)
}


# Eq. 5 -- but here we can optimize birth rate such that we get exactly N species after time t.
NtOptimizeBirthRate <- function(p, extinction.fraction, diversity, time, crown=TRUE){
    if(crown==TRUE){
        a=2
    }else{
        a=1
    }
    birth.rate <- p[1]
    death.rate <- extinction.fraction*birth.rate
    alpha.t <- AlphaT(birth.rate=birth.rate, death.rate=death.rate, time=time)
    approx.expected.diversity <- (a*exp((birth.rate-death.rate)*time))/(1-alpha.t^a)
    return(abs(approx.expected.diversity-diversity))
}
#How to run:
pp <- optimize(NtOptimizeBirthRate,interval=c(0,2), time=24.28312, extinction.fraction=0.92, diversity=36, tol=0.00000001)


# Eq. 6 and 7, includes Yule which is eq. 3 and 4.
EstDivRate <- function(birth.rate, death.rate, diversity, time, crown=TRUE) {
    eps <- death.rate/birth.rate

    if(crown == TRUE) {
        if(eps == 0) {
            net.div.mle <- (log(diversity) - log(2))/time
        } else {
            net.div.mle <- 1/time*(log(diversity/2*(1-eps^2)+ 2*eps+1/2*(1-eps)*sqrt(diversity*(diversity*eps^2-8*eps+2*n*eps+diversity)))-log(2))
        }
    }else{
        eps <- death.rate/birth.rate
        if(eps == 0) {
            net.div.mle <- log(diversity)/time
        } else {
            net.div.mle  <- 1/time*log(n*(1-eps)+eps)
        }
    }
    return(net.div.mle)
}


#Eq 10a
StemNtKmore <- function(k, birth, death.rate, time){
    beta.t <- BetaT(birth.rate=birth.rate, death.rate=death.rate, time=time)
    probNgeNtax <- beta.t ^ (k-1)
    return(probNgeNtax)
}


#Eq 11a
CrownNtKmore <- function(k, birth.rate, death.rate, time) {
    alpha.t <- AlphaT(birth.rate=birth.rate, death.rate=death.rate, time=time)
    beta.t <- BetaT(birth.rate=birth.rate, death.rate=death.rate, time=time)
    #probNgeNtax <- ((beta.t^(k-2))/ (1+alpha.t))* ((k * (1 - alpha.t - beta.t + (alpha.t*beta.t)) + alpha.t + (2*beta.t) - 1))
    probNgeNtax <- (beta.t^(k-2))*(k*(1 - alpha.t - beta.t + alpha.t*beta.t) + alpha.t + 2*beta.t -1)/(1+alpha.t)
    #print(probNgeNtax)
    #probNgeNtax <- (beta.t^(k-2))*(k*(1 - alpha.t - beta.t + alpha.t*beta.t) + alpha.t + 2*beta.t -1)/(1 - alpha.t + 2*alpha.t*beta.t)
    #print(probNgeNtax)
    return(probNgeNtax)
}


#Eq. 11b
CrownNtKless <- function(k, birth.rate, death.rate, time) {
    probNgeNtax <- CrownNtKmore(k=k, birth.rate=birth.rate, death.rate=death.rate, time=time)
    return(1-probNgeNtax)
}


#Unconditional probability of observing clades bigger than or equal to observed. Simply dividing this quantity by 1-alpha.t^2 results in same probability as in eq 11a.
MagSanUnconditionalProb <- function(birth.rate, death.rate, time, k){
    alpha.t <- AlphaT(birth.rate, death.rate, time)
    beta.t <- BetaT(birth.rate, death.rate, time)
    unconditional.crown.p <- (1-alpha.t)*(beta.t^(k-2))*(k*(1-alpha.t-beta.t+(alpha.t*beta.t))+ alpha.t + 2*beta.t - 1)
    return(uncondtional.crown.p)
}

#turnover=.31, eps=.55, time=48.9, observed.n=138, nsims=10000

#Raup equation A17. Provides the probability of observing exactly n tax after time t. Assumes lamdba != mu, and that you are looking at a stem lineage.
RaupA17 <- function(from, to, birth.rate, death.rate, time){
    res <- c()
    for(ntax.index in from:to){
        tmp <- (1-AlphaT(birth.rate, death.rate, time))*(1-BetaT(birth.rate, death.rate, time))*(BetaT(birth.rate, death.rate, time)^(ntax.index-1))
        res <- c(res, tmp)
    }
    return(sum(res))
}



###Notes:
#Prob(N=>i | N(t) > 0)
#conditional.prob.stem <- beta.t^(observed.n - 1)

#Prob(N(t) > 0)
#probability.survival.stem <- 1-alpha.t

#Prob(N(t)>0) & Prob(N=>i)
#combined.probs <- conditional.prob.stem * probability.survival.stem

#Can we confirm that this is true? Well, we can use RaupA17 for this:
#cum.prob <- RaupA17(138, 10000, birth.rate, death.rate, time)

#cum.prob == combined.probs

#Now in the crown case, we can make the same assumptions as we do for survival:

#probability.survival.crown <- (1-alpha.t)^2
#probability.survival.bigger.crown <- combined.probs ^ 2

#conditional.prob.crown <- CrownNtKmore(k=138, birth.rate=.2, death.rate=.11, time=48.9)



