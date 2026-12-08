

rm(list=ls())

library(diversitree)
library(hisse)
library(parallel)
library(TreeSim)
library(utils)

#Need this function because A and B are arbitrary
fixParOrder <- function(misse.fit, to.order="turn"){
	if(to.order == "turn"){
		if(misse.fit$solution["turnover0A"] > misse.fit$solution["turnover0B"]){
			tmp <- misse.fit$solution[1:4]
			misse.fit$solution["turnover0A"] <- tmp["turnover0B"]
			misse.fit$solution["turnover0B"] <- tmp["turnover0A"]
			misse.fit$solution["eps0A"] <- tmp["eps0B"]
			misse.fit$solution["eps0B"] <- tmp["eps0A"]
		}
		return(misse.fit)
	}
	if(to.order == "eps"){
		if(misse.fit$solution["eps0A"] > misse.fit$solution["eps0B"]){
			tmp <- misse.fit$solution[1:4]
			misse.fit$solution["turnover0A"] <- tmp["turnover0B"]
			misse.fit$solution["turnover0B"] <- tmp["turnover0A"]
			misse.fit$solution["eps0A"] <- tmp["eps0B"]
			misse.fit$solution["eps0B"] <- tmp["eps0A"]
		}
		return(misse.fit)
	}
}


GetSimModelMat <- function(model.list){
	model.pars.mat <- c()
	for(model.index in 1:length(model.list)){
		if(model.index == 1){
			model.pars.mat <- rbind(model.pars.mat, c(hisse:::ParameterTransformMiSSESpecial(model.list[[1]]$solution)[1:5], hisse:::ParameterTransformMiSSESpecial(model.list[[1]]$solution)[1:5], model.list[[1]]$solution["psi"]))
		}else{
			model.pars.mat <- rbind(model.pars.mat, c(hisse:::ParameterTransformMiSSESpecial(model.list[[model.index]]$solution)[1:10], model.list[[model.index]]$solution["psi"]))
		}
	}
	return(model.pars.mat)
}


DoReconOnSet <- function(phy, model.list, strat.intervals=FALSE){
	recon.list <- as.list(1:length(model.list))
	for(model.index in 1:length(model.list)){
		if(strat.intervals == TRUE){
			recon.list[[model.index]] <- MarginReconMiSSE(phy=phy, f=model.list[[model.index]]$f, pars=model.list[[model.index]]$solution, hidden.states=model.list[[model.index]]$hidden.states, condition.on.survival=TRUE, root.type="madfitz", root.p=NULL, includes.fossils=model.list[[model.index]]$includes.fossils, strat.intervals=model.list[[model.index]]$strat.intervals, AIC=model.list[[model.index]]$AIC, get.tips.only=TRUE)
		}else{
			recon.list[[model.index]] <- MarginReconMiSSE(phy=phy, f=model.list[[model.index]]$f, pars=model.list[[model.index]]$solution, hidden.states=model.list[[model.index]]$hidden.states, condition.on.survival=TRUE, root.type="madfitz", root.p=NULL, includes.fossils=model.list[[model.index]]$includes.fossils, k.samples=model.list[[model.index]]$k.samples, AIC=model.list[[model.index]]$AIC, get.tips.only=TRUE)
		}
	}
	return(recon.list)
}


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



AddNewFit2 <- function(rep_index, scenario="scenario1"){

	#Load runs that already contain the FBDT fits:
	runs <- list.files(pattern=paste0("^", scenario, ".*\\.added\\.Rsave$"))
	load(runs[rep_index])

	#This gets the relevant stuff to add to the table:
	true.psi <- local_results$true.psi[4]
	n.extant <- ntax <- local_results$n.extant[4]
	k <- local_results$k[4]
	m <- local_results$m[4]
	m.used <- local_results$m.used[4]
	rep_index <- local_results$rep[4]

	#Based on scenario the true parameters are used:
	if(scenario == "scenario1"){
		pars <- c(0.25, 0.5, 0.75, 0.75)
		sf <- 1
	}
	if(scenario == "scenario2"){
		pars <- c(0.25, 0.50, 0.55, 0.75)
		sf <- 1
	}
	if(scenario == "scenario3"){
		pars <- c(0.375, 0.375, 0.75, 0.75)
		sf <- 1
	}
	if(scenario == "scenario4"){
		pars <- c(0.5, 0.2, 0.7, 0.9)
		sf <- 0.75
	}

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
	k.ages <- f.species$timefrompresent[f.species$has_sampled_descendant]

	#Identify the corresponding original k-type fossils:
	keep <- vapply(original.k.ages,
		function(x) any(abs(x - k.ages) < 1e-8),
		logical(1))

	k.species <- pp$k.samples[keep, , drop=FALSE]
	k.used <- nrow(k.species)

	#Check that no m-type fossils have been removed:
	stopifnot(sum(!f$has_sampled_descendant) == sum(!f.species$has_sampled_descendant))

	#Check that all retained k fossils were found:
	stopifnot(k.used == length(k.ages))

	if(k.used == 0){
		k.species <- NULL
	}

	print(paste("Original k fossils:", length(original.k.ages)))
	print(paste("Retained k fossils:", k.used))
	
	#Fit species-level fossil representation:
	misse.species1 <- MiSSE(pp$phy, f=sf, turnover=1, eps=1, includes.fossils=TRUE, k.sample=k.species, trans.upper=10, turnover.upper=100, eps.upper=1.5)
	misse.species2 <- MiSSE(pp$phy, f=sf, turnover=c(1,2), eps=c(1,1), includes.fossils=TRUE, k.sample=k.species, trans.upper=10, turnover.upper=100, eps.upper=1.5)
	misse.species2 <- fixParOrder(misse.species2, to.order="turn")
	misse.species3 <- MiSSE(pp$phy, f=sf, turnover=c(1,1), eps=c(1,2), includes.fossils=TRUE, k.sample=k.species, trans.upper=10, turnover.upper=100, eps.upper=1.5)
	misse.species3 <- fixParOrder(misse.species3, to.order="eps")
	misse.species4 <- MiSSE(pp$phy, f=sf, turnover=c(1,2), eps=c(1,2), includes.fossils=TRUE, k.sample=k.species, trans.upper=10, turnover.upper=100, eps.upper=1.5)
	misse.species4 <- fixParOrder(misse.species4, to.order="turn")

	model.list <- as.list(1:4)
	model.list[[1]] <- misse.species1
	model.list[[2]] <- misse.species2
	model.list[[3]] <- misse.species3
	model.list[[4]] <- misse.species4
	model.list.red <- PruneRedundantModels(model.list)

	aic.weights <- GetAICWeights(model.list.red, criterion="AIC")
	model.pars.mat <- GetSimModelMat(model.list.red)

	model.list.species <- model.list
	model.ave.pars.species <- colSums(model.pars.mat * aic.weights)
	names(model.ave.pars.species) <- c("turnoverA", "epsA", "net_divA", "lambdaA", "muA", "turnoverB", "epsB", "net_divB", "lambdaB", "muB", "psi")

	#Now do reconstructions:
	recon.list.species <- DoReconOnSet(pp$phy, model.list.red)
	misse.species.tip <- GetModelAveRates(recon.list.species, type="tips")

	#Add the species-level results to the existing table:
	local_results <- rbind(local_results, data.frame(t(c(misse="species", rep=rep_index, true.lambda=pars[1:2]/(1+pars[3:4]), true.mu=(pars[1:2]*pars[3:4])/(1+pars[3:4]), true.psi=true.psi, m=m, m.used=m.used, k=k, k.used=k.used, n.extant=n.extant, true.turnover=pars[1:2], true.eps=pars[3:4], model.ave.pars.species)), stringsAsFactors=FALSE),
		stringsAsFactors=FALSE)
	session.stuff <- sessionInfo()
	save(session.stuff, model.list.species, model.list.kcensor, model.list.extant, model.list.zero, model.list.kiffy, model.list.full, model.list.strat, phy, f, pp, f.species, k.species, local_results, misse.species.tip, misse.kcensor.tip, misse.mk.full.tip, misse.mk.missinghalf.tip, misse.zero_k.tip, misse.mk.strat.tip, misse.extant.tip, true.tip.rates, recon.list.species, recon.list.kcensor, recon.list.full, recon.list.kiffy, recon.list.zero_k, recon.list.extant, recon.list.strat, file=paste(scenario, ntax, true.psi, rep_index, "added2.Rsave", sep="."))

	return(local_results)
}


DoSim <- function(rep.index, scenario){
	failed <- TRUE
	while(failed == TRUE){
		tmp <- NA
		try(tmp <- AddNewFit2(rep_index=rep.index, scenario=scenario))
		if(length(tmp)>1){
			print("you have done it!")
			failed <- FALSE
		}else{
			print("oops!")
		}
	}
}


#set1 <- mclapply(1:100, DoSim, scenario="scenario1", mc.cores=80)
#set2 <- mclapply(1:100, DoSim, scenario="scenario2", mc.cores=80)
#set3 <- mclapply(1:100, DoSim, scenario="scenario3", mc.cores=80)
#set4 <- mclapply(1:100, DoSim, scenario="scenario4", mc.cores=80)

runs <- list.files(pattern="^scenario1.*\\.added\\.Rsave$")
expected.outputs <- sub("\\.added\\.Rsave$", ".added2.Rsave", basename(runs))
completed.outputs <- list.files(pattern="\\.added2\\.Rsave$", ignore.case=TRUE)
missing.indices <- which(!tolower(expected.outputs) %in% tolower(completed.outputs))
missing.indices
set1 <- mclapply(missing.indices, AddNewFit2, scenario="scenario1", mc.cores=80)


