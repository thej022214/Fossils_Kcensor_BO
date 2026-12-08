rm(list=ls())

library(hisse)
library(tidyverse)
library(Metrics)
library(utils)
library(parallel)


GetSpeciesFossils <- function(f){
    #Remove fossils belonging to sampled extant species:
    f <- f[f$fossiltype_long != "surviving_terminal", ]
    #Order fossils from youngest to oldest:
    f <- f[order(f$timefrompresent), ]
    #Retain the most recent fossil on each original edge:
    f <- f[!duplicated(f$tipwardnode), ]
    #Each species now has only one fossil occurrence:
    f$order_on_branch <- rep(1, nrow(f))

    return(f)
}


AddNewFit2 <- function(rep_index){
    #Load runs that already contain the FBDT fits:
	runs <- list.files(pattern="^scenario.*\\.added\\.Rsave$")
	load(runs[rep_index])

    #This gets the relevant stuff to add to the table:
    true.psi <- local_results$true.psi[4]
    n.extant <- ntax <- local_results$n.extant[4]
    k <- local_results$k[4]
    m <- local_results$m[4]
    m.used <- local_results$m.used[4]
    rep_index <- local_results$rep[4]
    true.turnover <- local_results$true.turnover[4]
    true.eps <- local_results$true.eps[4]
    true.lambda <- local_results$true.lambda[4]
    true.mu <- local_results$true.mu[4]

	#Identify k fossils actually represented in the original analysis:
	original.k.ages <- as.numeric(pp$k.samples$timefrompresent)

	keep <- vapply(f$timefrompresent,
		function(x) any(abs(x - original.k.ages) < 1e-8),
		logical(1))

	#Retain all m fossils and the originally represented k fossils:
	f.original <- f[!f$has_sampled_descendant | keep, ]

	#Reduce fossil occurrences to a species-level representation:
	f.species <- GetSpeciesFossils(f.original)

	#Get the ages of retained k-type fossils:
	k.ages <- f.species$timefrompresent[
		f.species$has_sampled_descendant]

	#Identify the corresponding original k-type fossils:
	keep <- vapply(original.k.ages,
		function(x) any(abs(x - k.ages) < 1e-8),
		logical(1))

	k.species <- pp$k.samples[keep, , drop=FALSE]
	k.used <- nrow(k.species)

	#Check that no m-type fossils have been removed:
	stopifnot(sum(!f$has_sampled_descendant) ==
			  sum(!f.species$has_sampled_descendant))

	#Check that all retained k fossils were found:
	stopifnot(k.used == length(k.ages))

	if(k.used == 0){
		k.species <- NULL
	}	
	k.species <- pp$k.samples[keep, , drop=FALSE]
	k.used <- nrow(k.species)
	#Check that no m-type fossils have been removed:
	stopifnot(sum(!f$has_sampled_descendant) == sum(!f.species$has_sampled_descendant))
	#Check that all retained k fossils were found:
	stopifnot(k.used == length(k.ages))

	if(k.used == 0){
		k.species <- NULL
	}    
	
	print(paste("Original k fossils:", NROW(pp$k.samples)))
	print(paste("Retained k fossils:", k.used))

    #Fit the species-level fossil representation:
    misse.species <- MiSSE(pp$phy, turnover=1, eps=1, includes.fossils=TRUE, k.sample=k.species, sann=FALSE)

    #Add the species-level results to the existing table:
    local_results <- rbind(local_results, data.frame(t(c(misse="species", rep=rep_index, true.lambda=true.lambda, true.mu=true.mu, true.psi=true.psi, m=m, m.used=m.used, k=k, k.used=k.used, n.extant=n.extant, true.turnover=true.turnover, true.eps=true.eps,
            misse.species$solution[c("turnover0A", "eps0A", "psi")])), stringsAsFactors=FALSE), stringsAsFactors=FALSE)
    session.stuff <- sessionInfo()
    save(session.stuff, phy, f, pp, f.species, k.species, local_results, file=paste("scenario", true.lambda, true.mu, true.psi, rep_index, "added2.Rsave", sep="."))

    return(local_results)
}


DoSim <- function(rep.index, scenario){
	failed <- TRUE
	while(failed == TRUE){
		tmp <- NA
		try(tmp <- AddNewFit2(rep_index=rep.index))
		if(length(tmp)>1){
			print("you have done it!")
			failed <- FALSE
		}else{
			print("oops!")
		}
	}
}


set1 <- mclapply(1:1200, DoSim, scenario="scenario1", mc.cores=80)
