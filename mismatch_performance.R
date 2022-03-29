source("integrative_counter.R")

perfect_results <- aba_key[, .(spacer, target)][melted_results[!is.na(FDR) & type == "perfect", .(spacer, condition, LFC, FDR)], on = .(spacer)]
perfect_results[, perfect_LFC := LFC]
perfect_results[, perfect_FDR := FDR]

mismatch_results <- aba_key[, .(spacer, target, y_pred)][melted_results[!is.na(FDR) & type == "mismatch", .(spacer, condition, LFC, FDR)], on = .(spacer)]
mismatch_results[, mismatch_LFC := LFC]
mismatch_results[, mismatch_FDR := FDR]

mismatch_performance <- perfect_results[mismatch_results, on = .(target, condition)]

rbPal <- colorRampPalette(c('red','blue'))

mismatch_performance$col <- rbPal(2)[as.numeric(cut(mismatch_performance$y_pred,breaks = 2))]

setorder(mismatch_performance, condition, perfect_LFC)

plot(
	mismatch_LFC ~ perfect_LFC, 
	data = mismatch_performance, 
	pch = 20, 
	cex = 0.25, 
	col = alpha(col, 0.25))

