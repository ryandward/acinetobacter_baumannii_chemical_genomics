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

# Static references
##########################################################################################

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

aba_key <- fread("aba_key.tsv")

# Integrative data counts
##########################################################################################

data <- fread("experiment_33361_overall_guide_stats.tsv",
							col.names = c("spacer",
														"count",
														"sample"))

data <- rbind(
	data,
	fread(
		"round2/overall_stats.tsv",
		col.names = c("spacer",
									"count",
									"sample")))


# Integrative experimental design
##########################################################################################

data_design <- fread("jennifer_aba1_experimental_design.tsv", 
										 na.strings = c("NA"))

data_design <- rbind(
	data_design, 
	fread(
		"round2/experimental_design.tsv", 
		na.strings = c("NA")))

##########################################################################################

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
	# cellwidth = 20,
	# cellheight = 20,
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


to_plot_title <- paste("Integrative CPM Correlations")

to_plot <- pheatmap(
	plot_matrix,
	col = plot_colors,
	breaks = breaks,
	border_color = NA,
	# cellwidth = 20,
	# cellheight = 20,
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

contrast_levels_1 <- c("amikacin_T2_1 - none_T2_1",
										 "cefaclor_T2_1 - none_T2_1",
										 "colistin_T2_11 - none_T2_11",
										 "fosfomycin_T2_1 - none_T2_1",
										 "mecillinam_T2_1 - none_T2_1",
										 "minocycline_T2_11 - none_T2_11",
										 "none_T2_1 - none_T0_1",
										 "none_T2_11 - none_T0_11",
										 "polymyxin_b_T2_1 - none_T2_1",
										 "tetracycline_T2_1 - none_T2_1")

contrast_levels_2 <- c("none_T2_1 - none_T0_2",
										 "daptomycin_T2_2 - none_T2_1",
										 "nalidixic_acid_T2_2 - none_T2_1",
										 "tigecycline_T2_2 - none_T2_1",
										 "trimethoprim_T2_2 - none_T2_1",
										 "none_T2_3 - none_T0_3",
										 "actinomycinD_T2_3 - none_T2_3",
										 "chlorhexidine_T2_3 - none_T2_3",
										 "D_cycloserine_T2_3 - none_T2_3",
										 "imipenem_T2_3 - none_T2_3",
										 "none_T2_3 - none_T0_4",
										 "mupirocin_T2_4 - none_T2_3",
										 "myricetin_T2_4 - none_T2_3",
										 "novobiocin_T2_4 - none_T2_3")

contrast_levels <- c(contrast_levels_1, contrast_levels_2)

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

melted_results <-
	melted_results[aba_key[, .(y_pred, target, spacer)], on = .(spacer)]

melted_results[type == "control", locus_tag := "control"]

melted_results[type == "control", target := "control"]



guide_family_results <-
	melted_results[!is.na(FDR), .(med_LFC = median(LFC), FDR = stouffer(FDR)$p), by = .(locus_tag, target, condition)]

median_guide_family_results <- guide_family_results[, .(medLFC = median(med_LFC), FDR = stouffer(FDR)$p), by = .(condition, locus_tag)]


median_guide_family_results <-
	curated_names[median_guide_family_results, on = .(AB19606 == locus_tag)]
################################################################################

median_melted_results <-
	melted_results[!is.na(FDR), .(
		medLFC = median(LFC),
		FDR = stouffer(FDR)$p),
		by = .(locus_tag, gene_name, type, condition)]

################################################################################

median_melted_results <- curated_names[median_melted_results, on = .(AB19606 == locus_tag)]

################################################################################

setorder(median_melted_results, FDR)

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

median_melted_results[, gene_name_stylized := paste0("italic('", unique_name, "')")]


