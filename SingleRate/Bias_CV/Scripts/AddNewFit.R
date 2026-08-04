
rm(list=ls())
library(hisse)
library(tidyverse)
library(Metrics)
library(utils)
library(parallel)


AddNewFit <- function(rep_index){
	#Loads all runs in a directory:
	runs <- system(paste("ls -1 scenario*", sep=""), intern=TRUE)
	load(runs[rep_index])
	
	#This gets the relevant stuff to add to the table:
	true.psi <- local_results$true.psi[4]
	n.extant <- ntax <- local_results$n.extant[4]
	k <- local_results$k[4]
	k.used <- 0
	m <- local_results$m[4]
	m.used <- local_results$m.used[4]
	rep_index <- local_results$rep[4]
	true.turnover <- local_results$true.turnover[4]
	true.eps <- local_results$true.eps[4]
	true.lambda <- local_results$true.lambda[4]
	true.mu <- local_results$true.mu[4]

	#k.zero.censored tests. Same as the ones used in Beaulieu & OMeara:
	misse.zero_kcensor <- MiSSE(pp$phy, turnover=1, eps=1, includes.fossils=TRUE, sann=FALSE)

    local_results <- rbind(local_results,
	data.frame(t(c(misse="zero_kcensor", rep=rep_index, true.lambda=true.lambda, true.mu=true.mu, true.psi=true.psi, m=m, m.used=m.used, k=k, k.used=0, n.extant=n.extant, true.turnover=true.turnover, true.eps=true.eps, misse.zero_kcensor$solution[c("turnover0A", "eps0A", "psi")])), stringsAsFactors=FALSE), stringsAsFactors=FALSE)
    
    session.stuff <- sessionInfo()
	save(session.stuff, phy, f, pp, local_results, file = file.path("SingleRate_added", paste("scenario", true.lambda, true.mu, true.psi, rep_index, "added.Rsave", sep=".")))

	return(local_results)
}


DoSim <- function(rep.index, scenario){
	failed <- TRUE
	while(failed == TRUE){
		tmp <- NA
		try(tmp <- AddNewFit(rep_index=rep.index, scenario=scenario))
		if(length(tmp)>1){
			print("you have done it!")
			failed <- FALSE
		}else{
			print("oops!")
		}
	}
}


set1 <- mclapply(1:1200, DoSim, scenario="scenario1", mc.cores=50)
