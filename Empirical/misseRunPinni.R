

library(hisse)

phy <- read.tree("pinniped_median_noanc.tre")
#k.samps <- read.csv("pinniped_k_samples_full_noanc.csv")
#### you will have to change below to make sure its correct:
f <- 1
#DoOneRun <- function(iteration, phy, f){
possible.combos <- generateMiSSEGreedyCombinations(turnover.tries=sequence(5), eps.tries=sequence(1), vary.both=TRUE, fixed.eps.tries=NA)
possible.combos$fixed.eps <- as.numeric(possible.combos$fixed.eps)

cat("START MiSSEGreedy\n", file = stderr())

model.set.misse <- MiSSEGreedy(phy=phy, extinct.tol=.Machine$double.eps^.25, possible.combos=possible.combos, stop.deltaAICc=10, chunk.size=5, f=1, includes.fossils=TRUE, k.samples=k.samps, strat.intervals=NULL, n.cores=5, sann=TRUE, check.fits = FALSE, remove.bad = FALSE, save.file = "pinni_MiSSEGreedy_checkpoint.RData")
cat("END MiSSEGreedy\n", file = stderr())
saveRDS(model.set.misse, "pinni_MiSSEGreedy_fits.rds")
model.set.misse.pruned <- PruneRedundantModels(model.set.misse)
model.recons.misse <- vector("list", length(model.set.misse.pruned))
for(model_index in seq_along(model.set.misse.pruned)) {
	cat("Reconstructing model:", model_index, "\n")
	mod <- model.set.misse.pruned[[model_index]]
	stopifnot(!is.null(mod$phy), inherits(mod$phy, "phylo"), !is.null(mod$solution), all(is.finite(mod$solution)), !is.null(mod$AIC), is.finite(mod$AIC))
	nturnover <- length(unique(mod$turnover))
	hisse_recon <- MarginReconMiSSE(phy = mod$phy, f = 1, hidden.states = nturnover, pars = mod$solution, extinct.tol = .Machine$double.eps^.25, AIC = mod$AIC, includes.fossils = TRUE, k.samples = k.samps, strat.intervals = NULL, n.cores = 5)
	model.recons.misse[[model_index]] <- hisse_recon
	saveRDS(model.recons.misse, "pinni_MiSSE_reconstructions.rds")
}

tip.rates.misse <- GetModelAveRates(model.recons.misse, type = c("tips"))
tip.rates.misse <- tip.rates.misse[order(tip.rates.misse$taxon),]
save(model.set.misse, model.set.misse.pruned, model.recons.misse, tip.rates.misse, file="pinni_FBDwK_run.Rsave")



