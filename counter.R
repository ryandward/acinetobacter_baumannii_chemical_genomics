require('pacman');

p_load(
	clipr, 
	ggthemr, 
	data.table, 
	scales, 
	edgeR, 
	statmod, 
	poolr, 
	pheatmap, 
	svglite, 
	ggplot2, 
	ggrepel, 
	Rtsne, 
	pracma, 
	colourpicker, 
	RColorBrewer)


lps_enrichment <- fread("abw00540.txt", header = FALSE, col.names = c("AB030"))
NADH_enrichment <- fread("CL:850.txt", header = FALSE, col.names = c("AB030"))

curated_names <- fread("curated_names.tsv")

aba_bed <- fread("CP046654.1.bed",
								 col.names = c("chromosome",
								 							"left",
								 							"right",
								 							"locus_tag",
								 							"gene_name",
								 							"strand",
								 							"coding",
								 							"completeness"))

data <- fread("experiment_33361_overall_guide_stats.tsv",
							col.names = c("spacer",
														"count",
														"sample"))


aba_key <- fread("aba_key.tsv")

data_design <- fread("jennifer_aba1_experimental_design.tsv", 
										 na.strings = c("NA"))


setorder(data, sample)
setorder(data_design, sample)


# define the experimental design space to only take into consideration "tubes"
data_design <- data_design[experiment == "tube"]

# keep only the counts that are in the experimental design space
data <- data[sample %in% data_design$sample]

data_grid <- data.table::dcast(
	data, 
	spacer ~ sample,
	value.var = "count", 
	fill = 0)

################################################################################
# Check for Data Integrity in naming scheme

data_grid_remelted <- melt(data_grid, variable.name = "sample", value.name = "count", id.vars = c('spacer'))

setorder(data_grid_remelted, sample)

################################################################################

data_grid_matrix <- data.matrix(data_grid[, -c("spacer")])

row.names(data_grid_matrix) <- data_grid$spacer

crossjoin_correlation_grid <- cor(data_grid_matrix)

# Create a square matrix from the list of pairwise sample correlations.

################################################################################

plot_matrix <- crossjoin_correlation_grid

break_halves <- length(unique(as.vector(plot_matrix)))

breaks <- c(
	seq(min(plot_matrix),
			median(plot_matrix),
			length.out = break_halves)[-break_halves],
	seq(median(plot_matrix),
			max(plot_matrix),
			length.out = break_halves))

breaks <- breaks[-length(breaks)]

breaks <- c(breaks, 0.99999999)

plot_colors <-
	c(colorRampPalette(c("#ba000d", "white"))(break_halves)[-break_halves],
		colorRampPalette(c("white", "#007ac1"))(break_halves)[-c(1, break_halves)])

plot_colors <-
	colorRampPalette(c("white", "#007ac1"))(break_halves * 2 - 1)[-c(1, break_halves)]


to_plot_title <- paste("Raw Count sample Correlations")

to_plot <- pheatmap(
	plot_matrix,
	col = plot_colors,
	breaks = breaks,
	border_color = NA,
	cellwidth = 20,
	cellheight = 20,
	main = to_plot_title,
	angle_col = 315,
	# fontsize_col = 10,
	# fontsize_row = 10,
	# cluster_cols = FALSE,
	show_rownames = TRUE,
	show_colnames = TRUE,
	clustering_method = "ward.D2",
	# clustering_distance_rows = "maximum",
	# clustering_distance_cols = "maximum"
)

print(to_plot)

################################################################################

################################################################################

data_grid_matrix <- data.matrix(data_grid[, -c("spacer")])
row.names(data_grid_matrix) <- data_grid$spacer

data_group <- factor(data_design[,  paste(drug,  timing, batch, sep = "_")],
										 levels = unique(data_design[,  paste(drug,  timing, batch, sep = "_")]))

data_permut <-  model.matrix( ~ 0 + data_group)

colnames(data_permut) <- levels(data_group)
rownames(data_permut) <- colnames(data_grid_matrix)

data_permut_check <- melt(data.table(data_permut, keep.rownames = TRUE), id.vars = "rn")[value==1][, .(rn, variable)]
data_permut_check <- data_permut_check[data_design, on = .(rn==sample)]


data_y <- DGEList(counts = data_grid_matrix, 
									group = data_group, 
									genes = row.names(data_grid_matrix))

# data_keep <- filterByExpr(data_y, data_group)
data_keep <- rowSums(cpm(data_y) > 0.5) >= 4

data_y <- data_y[data_keep, , keep.lib.sizes = FALSE]
data_y <- calcNormFactors(data_y)
data_y <- estimateDisp(data_y, data_permut)

plotBCV(data_y)

data_fit <- glmQLFit(data_y, data_permut, robust = TRUE)

plotQLDisp(data_fit)

data_CPM <- cpm(data_y, prior.count = 1)

colnames(data_CPM) <- factor(data_design[,  paste(drug, timing, batch, rep, sep = "_")])

################################################################################
# CPM Heatmap

plot_grid <- cor(data_CPM)

plot_matrix <- data.matrix(plot_grid)

break_halves <- length(unique(as.vector(plot_matrix)))

breaks <- c(
	seq(min(plot_matrix),
			median(plot_matrix),
			length.out = break_halves)[-break_halves],
	seq(median(plot_matrix),
			max(plot_matrix),
			length.out = break_halves))

breaks <- breaks[-length(breaks)]

breaks <- c(breaks, 0.99999999)

plot_colors <-
	c(colorRampPalette(c("#ba000d", "white"))(break_halves)[-break_halves],
		colorRampPalette(c("white", "#007ac1"))(break_halves)[-c(1, break_halves)])

plot_colors <-
	colorRampPalette(c("white", "#007ac1"))(break_halves * 2 - 1)[-c(1, break_halves)]


to_plot_title <- paste("Raw Count sample Correlations")

to_plot <- pheatmap(
	plot_matrix,
	col = plot_colors,
	breaks = breaks,
	border_color = NA,
	cellwidth = 20,
	cellheight = 20,
	main = to_plot_title,
	angle_col = 315,
	# fontsize_col = 10,
	# fontsize_row = 10,
	# cluster_cols = FALSE,
	show_rownames = TRUE,
	show_colnames = TRUE,
	clustering_method = "ward.D2",
	# clustering_distance_rows = "maximum",
	# clustering_distance_cols = "maximum"
)

print(to_plot)
# / CPM heatmap
################################################################################

aba_genome <- aba_bed[aba_key[, .(spacer, type, locus_tag)], on = .(locus_tag)]

colnames(data_permut) <- gsub("\\.", "_", colnames(data_permut))
colnames(data_permut) <- gsub(" ", "_", colnames(data_permut))

contrast_levels <- c("amikacin_T2_1 - none_T2_1",
										 "cefaclor_T2_1 - none_T2_1",
										 "colistin_T2_11 - none_T2_11",
										 "fosfomycin_T2_1 - none_T2_1",
										 "mecillinam_T2_1 - none_T2_1",
										 "minocycline_T2_11 - none_T2_11",
										 "none_T2_1 - none_T0_1",
										 "none_T2_11 - none_T0_11",
										 "polymyxin_b_T2_1 - none_T2_1",
										 "tetracycline_T2_1 - none_T2_1")

data_contrast <- makeContrasts(contrasts = contrast_levels, levels = data_permut)

########################

results_FDR <- aba_genome[, .(genes = unique(spacer))]
results_LFC <- aba_genome[, .(genes = unique(spacer))]

########################

for (i in 1:ncol(data_contrast)){
	
	results <- glmQLFTest(data_fit, contrast = data_contrast[,i])
	results <- topTags(results, n = Inf)
	results <- data.table(results$table)
	
	print(paste("Processing results for", contrast_levels[i], "..."))
	
	results_FDR <- results[, .(genes, FDR)][results_FDR, on = .(genes)]
	setnames(results_FDR, "FDR", contrast_levels[i])
	
	results_LFC <- results[, .(genes, logFC)][results_LFC, on = .(genes)]
	setnames(results_LFC, "logFC", contrast_levels[i])
	
}


################################################################################

melted_results_FDR <-
	data.table::melt(
		results_FDR,
		id.vars = c("genes"),
		variable.name = "condition",
		value.name = "FDR",
		measure.vars = contrast_levels
	)

melted_results_FDR <- melted_results_FDR[!is.na(FDR)]

################################################################################

melted_results_LFC <-
	data.table::melt(
		results_LFC,
		id.vars = c("genes"),
		variable.name = "condition",
		value.name = "LFC",
		measure.vars = contrast_levels
	)

################################################################################

melted_results <-
	melted_results_LFC[
		melted_results_FDR,
		on = .(genes, condition)]

melted_results <- melted_results[!is.na(FDR)]

melted_results <-
	aba_genome[melted_results, on = .(spacer == genes)]

melted_results[
	, LFC := melted_results[
		i  = type == "control",
		j  = .(ctrl_medLFC = median(LFC, na.rm = TRUE)),
		by = .(condition)][
			i  = .SD,
			on = .(condition),
			j  = .(adj_medLFC = LFC - ctrl_medLFC),
			by = .EACHI]$adj_medLFC]

################################################################################

median_melted_results <-
	melted_results[, .(
		medLFC = median(LFC),
		FDR = stouffer(FDR)$p),
		by = .(locus_tag, gene_name, type, condition)]

################################################################################

median_melted_results <- curated_names[median_melted_results, on = .(AB19606 == locus_tag)]

################################################################################

setorder(median_melted_results, FDR)

################################################################################
# 
# results_FDR <- aba_genome[results_FDR, on = .(spacer == genes)]
# results_LFC <- aba_genome[results_LFC, on = .(spacer == genes)]
# 
# ########################
# 
# melted_results_FDR <- 
# 	data.table::melt(
# 		results_FDR, 
# 		id.vars = c(
# 			"locus_tag",
# 			"gene_name",
# 			"type",
# 			"spacer"),
# 		variable.name = "condition", 
# 		value.name = "FDR",
# 		measure.vars = contrast_levels)
# 
# melted_results_LFC <- 
# 	data.table::melt(
# 		results_LFC, 
# 		id.vars = c(
# 			"locus_tag",
# 			"gene_name",
# 			"type",
# 			"spacer"),
# 		variable.name = "condition", 
# 		value.name = "LFC",
# 		measure.vars = contrast_levels)
# 
# melted_results_LFC[
# 	, LFC := melted_results_LFC[
# 		i  = type == "control",
# 		j  = .(ctrl_medLFC = median(LFC, na.rm = TRUE)),
# 		by = .(condition)][
# 			i  = .SD, # In this case, .SD is multiple in nature -- it refers to each of these sub-data.tables, one-at-a-time
# 			on = .(condition),
# 			j  = .(adj_medLFC = LFC - ctrl_medLFC),
# 			by = .EACHI]$adj_medLFC]
# 
# melted_results <- 
# 	melted_results_LFC[
# 		melted_results_FDR, 
# 		on = .(locus_tag, gene_name, type, spacer, condition)]
# 
# melted_results <- melted_results[!is.na(FDR)]
# 
# median_melted_results <- 
# 	melted_results[
# 		, 
# 		.(medLFC = median(LFC), 
# 			FDR = stouffer(FDR)$p), 
# 		by = .(locus_tag, gene_name, type, condition)]
# 
# median_melted_results[
# 	, medLFC := median_melted_results[
# 		i = type == "control",
# 		j = .(ctrl_medLFC = median(medLFC)),
# 		by = .(condition)][
# 			i  = .SD, # In this case, .SD is multiple in nature -- it refers to each of these sub-data.tables, one-at-a-time
# 			on = .(condition),
# 			j  = .(adj_medLFC = medLFC - ctrl_medLFC),
# 			by = .EACHI]$adj_medLFC]
# 
# tube_results_LFC <- data.table::dcast(median_melted_results, locus_tag + gene_name + type  ~ condition , value.var = "medLFC")
# tube_results_FDR <- data.table::dcast(median_melted_results, locus_tag + gene_name + type  ~ condition , value.var = "FDR")
# 
# tube_results_LFC$gene_name <- NULL
# tube_results_FDR$gene_name <- NULL
# 
# 
# curated_names <- fread ("curated_names.tsv")
# 
# tube_results_LFC <- curated_names[tube_results_LFC, on = .(AB19606 == locus_tag)]
# tube_results_FDR <- curated_names[tube_results_FDR, on = .(AB19606 == locus_tag)]
# 
# # fwrite(tube_results_LFC, "jennifer_tube_results_LFC.tsv", sep = "\t")
# # fwrite(tube_results_FDR, "jennifer_tube_results_FDR.tsv", sep = "\t")
# 
# ################################################################################
# # heatmap of FDR by condition
# 
# plot_grid <- cor(tube_results_FDR[, -c(1:8)])
# plot_matrix <- cor(plot_grid)
# 
# break_halves <- length(unique(as.vector(plot_matrix)))
# 
# breaks <- c(
# 	seq(min(plot_matrix), 
# 			median(0), 
# 			length.out = break_halves)[-break_halves], 
# 	seq(median(0), 
# 			max(plot_matrix), 
# 			length.out = break_halves))
# 
# breaks <- breaks[-length(breaks)]
# breaks <- c(breaks, 0.99999999)
# 
# plot_colors <- c(
# 	colorRampPalette(c("#ba000d", "white"))(break_halves)[-break_halves], 
# 	colorRampPalette(c("white", "#007ac1"))(break_halves)[-c(1, break_halves)])
# 
# to_plot_title <- paste("R-squared Clustering of FDR")
# 
# to_plot <- pheatmap(plot_matrix,
# 										col = plot_colors,
# 										breaks = breaks,
# 										border_color = NA,
# 										cellwidth = 20,
# 										cellheight = 20,
# 										main = to_plot_title,
# 										angle_col = 315,
# 										cutree_rows = 5,
# 										cutree_cols = 5,
# 										show_rownames = TRUE,
# 										show_colnames = TRUE,
# 										clustering_method = "ward.D",
# 										clustering_distance_rows = "maximum",
# 										clustering_distance_cols = "maximum"
# )
# 
# print(to_plot)
# 
# ################################################################################
# # heatmap of LFC by condition
# 
# plot_grid <- cor(tube_results_LFC[, -c(1:8)])
# plot_matrix <- cor(plot_grid)
# 
# break_halves <- length(unique(as.vector(plot_matrix)))
# 
# breaks <- c(
# 	seq(min(plot_matrix), 
# 			median(0), 
# 			length.out = break_halves)[-break_halves], 
# 	seq(median(0), 
# 			max(plot_matrix), 
# 			length.out = break_halves))
# 
# breaks <- breaks[-length(breaks)]
# breaks <- c(breaks, 0.99999999)
# 
# plot_colors <- c(
# 	colorRampPalette(c("#ba000d", "white"))(break_halves)[-break_halves], 
# 	colorRampPalette(c("white", "#007ac1"))(break_halves)[-c(1, break_halves)])
# 
# to_plot_title <- paste("R-squared Clustering of LFC")
# 
# to_plot <- pheatmap(plot_matrix,
# 										col = plot_colors,
# 										breaks = breaks,
# 										border_color = NA,
# 										cellwidth = 20,
# 										cellheight = 20,
# 										main = to_plot_title,
# 										angle_col = 315,
# 										cutree_rows = 5,
# 										cutree_cols = 5,
# 										show_rownames = TRUE,
# 										show_colnames = TRUE,
# 										clustering_method = "ward.D",
# 										clustering_distance_rows = "maximum",
# 										clustering_distance_cols = "maximum"
# )
# 
# print(to_plot)
# 
# #/heatmap
################################################################################

CPM_melted <- melt(
	data.table(
		data_CPM, 
		keep.rownames = "spacer"), 
	id.vars = "spacer", 
	variable.name = "sample", 
	value.name = "CPM")

setorder(CPM_melted, sample)

CPM_melted <- aba_key[, .(spacer, type, locus_tag)][CPM_melted, on = .(spacer)]

CPM_melted <- aba_bed[, .(locus_tag, gene_name)][CPM_melted, on = .(locus_tag)]

CPM_melted[, condition := gsub("_[0-9]*$", "", sample)]

################################################################################

# for(i in unique(CPM_melted$sample)){
# 	hist(
# 		log2(CPM_melted[type == "control" & sample == i]$CPM), 
# 		main = i,
# 		xlab = "Log[2] CPM",
# 		xlim = c(
# 			CPM_melted[!is.na(log2(CPM)) & !is.infinite(log2(CPM)), min(log2(CPM))],
# 			CPM_melted[!is.na(log2(CPM)) & !is.infinite(log2(CPM)), max(log2(CPM))]),
# 	) 
# }


# median_melted_results[!STRING_names %like% "IX87" & !STRING_names %like% "AIL", gene_name_stylized := paste0("italic('", STRING_names, "')")]
# median_melted_results[STRING_names %like% "IX87" | STRING_names %like% "AIL", gene_name_stylized := paste0("bold('", STRING_names, "')")]
# median_melted_results[type == "control", gene_name_stylized := paste0("bold('", "control", "')")]

median_melted_results[, gene_name_stylized := paste0("italic('", unique_name, "')")]

