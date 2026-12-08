
#LTT:
library(phytools)
fossil.tree <- read.tree("/Users/jeremybeaulieu/Fossils_Kcensor_BO/Empirical/trees/pinniped_median_noanc.tre")
obj.fossil <- ltt(fossil.tree, drop.extinct = FALSE, plot = FALSE)
extant.tree <- read.tree("/Users/jeremybeaulieu/Fossils_Kcensor_BO/Empirical/trees/pinniped_median_extant.tre")
obj.extant <- ltt(extant.tree, plot = FALSE)
obj.fossil$times <- max(obj.fossil$times) - obj.fossil$times
obj.extant$times <- max(obj.extant$times) - obj.extant$times

# Plot the LTT curve for extant and fossil tree:
pdf("Pinniped_LTT.pdf", width = 6, height = 3)
plot(obj.fossil, log="y", log.lineages = FALSE, xlim = c(30, 0), main = "", xlab = "Time (before present)", ylab = "Lineages (N)", col = "#287C91", lwd = 2.5)
lines(obj.extant$times, obj.extant$ltt, col = "#D18A40", xlim = c(30, 0), lwd = 2.5)
legend("bottomright", legend = c("Including fossils", "Extant only"), col = c("#287C91", "#D18A40"), lty = c(1, 1), lwd = 2.5, bty = "n")
dev.off()


### Recon Plots
# Net div by treatment -- model-averaged:
div.colors <- grDevices::colorRampPalette(c("#3B4CC0", "#94B4E9", "#F5F5F2", "#E99B81", "#B40426"))(256)

pdf("Pinniped_MiSSE_modave.pdf", width = 7, height = 5)
par(mfrow = c(1, 3), mar = c(1, 1, 2, 1), oma = c(0, 0, 0, 0))

load("/Users/jeremybeaulieu/Fossils_Kcensor_BO/Empirical/fbd_all/pinni_FBDwK_run.Rsave")
recon.fbd.k <- model.recons.misse
fit.fbd.k <- model.set.misse.pruned
tt <- plot.misse.states(recon.fbd.k, rate.param = "net.div", rate.range = c(-0.02, 0.02), rate.colors = div.colors, lims.percentage.correction = 0, show.tip.label = FALSE, type = "phylogram")
title(main = "A. FBD with k fossils")

load("/Users/jeremybeaulieu/Fossils_Kcensor_BO/Empirical/fbd/pinni_FBD_run.Rsave")
recon.fbd.naive <- model.recons.misse
fit.fbd.naive <- model.set.misse.pruned
plot.misse.states(recon.fbd.naive, rate.param = "net.div", rate.range = c(-0.02, 0.02), rate.colors = div.colors, lims.percentage.correction = 0, show.tip.label = FALSE, type = "phylogram")
title(main = "B. FBD without k fossils")

load("/Users/jeremybeaulieu/Fossils_Kcensor_BO/Empirical/fbdt/pinni_FBDT_run.Rsave")
recon.fbdt <- model.recons.misse
fit.fbdt <- model.set.misse.pruned
plot.misse.states(recon.fbdt, rate.param = "net.div", rate.range = c(-0.02, 0.02), rate.colors = div.colors, lims.percentage.correction = 0, show.tip.label = FALSE, type = "phylogram")
title(main = "C. FBDT")

dev.off()

# Net div by treatment -- best -- Not used, but basically similar:
div.colors <- grDevices::colorRampPalette(c("#3B4CC0", "#94B4E9", "#F5F5F2", "#E99B81", "#B40426"))(256)

pdf("Pinniped_MiSSE_best.pdf", width = 7, height = 4.5)
par(mfrow = c(1, 3), mar = c(1, 1, 2, 1), oma = c(0, 0, 0, 0))

load("/Users/jeremybeaulieu/Fossils_Kcensor_BO/Empirical/fbd_all/pinni_FBDwK_run.Rsave")
recon.fbd.k <- model.recons.misse[[3]]
fit.fbd.naive <- model.set.misse.pruned

plot.misse.states(recon.fbd.k, rate.param = "net.div", rate.range = c(-0.02, 0.02), rate.colors = div.colors, lims.percentage.correction = 0, show.tip.label = FALSE, type = "phylogram")
title(main = "A. FBD with k fossils")

load("/Users/jeremybeaulieu/Fossils_Kcensor_BO/Empirical/fbd/pinni_FBD_run.Rsave")
recon.fbd.naive <- model.recons.misse[[2]]
plot.misse.states(recon.fbd.naive, rate.param = "net.div", rate.range = c(-0.02, 0.02), rate.colors = div.colors, lims.percentage.correction = 0, show.tip.label = FALSE, type = "phylogram")
title(main = "B. FBD without k fossils")

load("/Users/jeremybeaulieu/Fossils_Kcensor_BO/Empirical/fbdt/pinni_FBDT_run.Rsave")
recon.fbdt <- model.recons.misse[[2]]
plot.misse.states(recon.fbdt, rate.param = "net.div", rate.range = c(-0.02, 0.02), rate.colors = div.colors, lims.percentage.correction = 0, show.tip.label = FALSE, type = "phylogram")
title(main = "C. FBDT")

dev.off()



