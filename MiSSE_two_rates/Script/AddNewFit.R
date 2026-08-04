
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


AddNewFit <- function(rep_index, scenario="scenario1"){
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
	
	#Based on scenario the true parameters are used:
	if(scenario == "scenario1"){
		pars <- c(0.25,0.5, 0.75, 0.75)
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
	
	#k.zero.censored tests. Same as the ones used in Beaulieu & OMeara:
	misse.zero_k1 <- MiSSE(pp$phy, f=sf, turnover=1, eps=1, includes.fossils=TRUE, trans.upper=10, turnover.upper=100, eps.upper=1.5)
	misse.zero_k2 <- MiSSE(pp$phy, f=sf, turnover=c(1,2), eps=c(1,1), includes.fossils=TRUE, trans.upper=10, turnover.upper=100, eps.upper=1.5)
	misse.zero_k2 <- fixParOrder(misse.zero_k2, to.order="turn")
	misse.zero_k3 <- MiSSE(pp$phy, f=sf, turnover=c(1,1), eps=c(1,2), includes.fossils=TRUE, trans.upper=10, turnover.upper=100, eps.upper=1.5)
	misse.zero_k3 <- fixParOrder(misse.zero_k3, to.order="eps")
	misse.zero_k4 <- MiSSE(pp$phy, f=sf, turnover=c(1,2), eps=c(1,2), includes.fossils=TRUE, trans.upper=10, turnover.upper=100, eps.upper=1.5)
	misse.zero_k4 <- fixParOrder(misse.zero_k4, to.order="turn")
	model.list <- as.list(1:4)
	model.list[[1]] <- misse.zero_k1
	model.list[[2]] <- misse.zero_k2
	model.list[[3]] <- misse.zero_k3
	model.list[[4]] <- misse.zero_k4
	model.list.red <- PruneRedundantModels(model.list)
    
	aic.weights <- GetAICWeights(model.list.red, criterion = "AIC")
	model.pars.mat <- GetSimModelMat(model.list.red)
    
	model.list.kcensor <- model.list
	model.ave.pars.kcensor <- colSums(model.pars.mat * aic.weights)
	names(model.ave.pars.kcensor) <- c("turnoverA", "epsA", "net_divA", "lambdaA", "muA", "turnoverB", "epsB", "net_divB", "lambdaB", "muB", "psi")
    
	##Now do reconstructions:
	recon.list.kcensor <- DoReconOnSet(pp$phy, model.list.red)
	misse.kcensor.tip <- GetModelAveRates(recon.list.zero_k, type="tips")
	
    local_results <- rbind(local_results,
     data.frame(t(c(misse="zero_kcensor", rep=rep_index, true.lambda=pars[1:2]/(1+pars[3:4]), true.mu=(pars[1:2]*pars[3:4])/(1+pars[3:4]), true.psi=true.psi, m=m, m.used=m.used, k=k, k.used=0, n.extant=n.extant, true.turnover=pars[1:2], true.eps=pars[3:4], model.ave.pars.kcensor)), stringsAsFactors=FALSE),
     stringsAsFactors=FALSE)
    
    session.stuff <- sessionInfo()
    save(session.stuff, model.list.kcensor, model.list.extant, model.list.zero, model.list.kiffy, model.list.full, model.list.strat, phy, f, pp, local_results, misse.kcensor.tip, misse.mk.full.tip, misse.mk.missinghalf.tip, misse.zero_k.tip, misse.mk.strat.tip, misse.extant.tip, true.tip.rates, recon.list.kcensor, recon.list.full, recon.list.kiffy, recon.list.zero_k, recon.list.extant, recon.list.strat, file=paste(scenario, ntax, true.psi, rep_index, "added.Rsave", sep="."))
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


set1 <- mclapply(1:100, DoSim, scenario="scenario1", mc.cores=20)
#set2 <- mclapply(1:100, DoSim, scenario="scenario2", mc.cores=20)
#set3 <- mclapply(1:100, DoSim, scenario="scenario3", mc.cores=20)
#set4 <- mclapply(1:100, DoSim, scenario="scenario4", mc.cores=20)

