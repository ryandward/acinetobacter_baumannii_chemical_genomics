require('pacman');

rejects <- c(
	"nalidixic_acid_T2_2", 
	"actinomycinD_T2_3", 
	"colistin_T2_11", 
	"minocycline_T2_11", 
	"polymyxin_b_T2_1"
	)

p_load(
	BiocManager,
	tidyverse, 
	ggplot2, 
	data.table, 
	ggrepel, 
	hrbrthemes, 
	viridis, 
	ggallin, 
	gtools, 
	pheatmap, 
	poolr)

p_load_gh("r-tools/scales")

curated_names <- fread("curated_names.tsv")

aba_bed <- fread(
	"CP046654.1.bed",
	col.names = c(
		"chromosome",
		"left",
		"right",
		"locus_tag",
		"gene_name",
		"strand",
		"coding",
		"completeness"))

#counts from your data
data1 <- fread("round3/overall_stats_1.tsv",
							 col.names = c("spacer",
							 							"count",
							 							"sample"))
data2 <- fread("round3/overall_stats_2.tsv",
							 col.names = c("spacer",
							 							"count",
							 							"sample"))

#adjust sample names to a common format and combine stats from different runs

data1$sample <- recode(
	data1$sample, 
	"AbJT1-0-A1T2" = "1AbJT1", 
	"AbJT1-0-B1T2" = "1AbJT2", 
	"AbJT1-4-2-A1T2" = "1AbJT3", 
	"AbJT1-4-2-B1T2" = "1AbJT4",
	"AbJT1-13-1-A1T2" = "1AbJT5", 
	"AbJT1-13-1-B1T2" = "1AbJT6", 
	"AbJT1-25-1-A1T2" = "1AbJT7", 
	"AbJT1-25-1-B1T2" = "1AbJT8",
	"AbJT1-32-2-A1T2" = "1AbJT9",
	"AbJT1-32-2-B1T2" = "1AbJT10",
	"AbJT1-41-1-A1T2" = "1AbJT11",
	"AbJT1-41-1-B1T2" = "1AbJT12",
	"AbJT1-51-2-A1T2" = "1AbJT13",
	"AbJT1-51-2-B1T2" = "1AbJT14",
	"AbJT1-A1T0" = "1AbJT15",
	"AbJT1-B1T0" = "1AbJT16",
	"AbJT11-0-A1T2" = "1AbJT17", 
	"AbJT11-0-B1T2" = "1AbJT18", 
	"AbJT11-204-1-A1T2" = "1AbJT19", 
	"AbJT11-204-1-B1T2" = "1AbJT20",
	"AbJT11-20-5-A1T2" = "1AbJT21",
	"AbJT11-20-5-B1T2" = "1AbJT22", 
	"AbJT11-A1T0" = "1AbJT23", 
	"AbJT11-B1T0" = "1AbJT24")

data.design <- fread(
	"round3/combined_experimental_design.tsv",
	na.strings = c("NA"))


aba_key <- fread("aba_key.tsv")

data.design <- data.design %>% mutate(
	condition = paste(drug, timing, batch, sep = "_"),
	condition = gsub(" ", "_", condition)) %>%
	filter(!condition %in% rejects)

data <- rbind(data1, data2)

#aba key = which guides go to which gene
aba_key <- fread("aba_key.tsv")


# define the experimental design space to only take into consideration "tubes"
data.design <- data.design[experiment == "tube"]

# keep only the counts that are in the experimental design space
data <- data[sample %in% data.design$sample]

setorder(data, sample)
setorder(data.design, sample)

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

data_group <- factor(data.design[,  paste(drug,  timing, batch, sep = "_")],
										 levels = unique(data.design[,  paste(drug,  timing, batch, sep = "_")]))

data_permut <-  model.matrix( ~ 0 + data_group)

colnames(data_permut) <- levels(data_group)
rownames(data_permut) <- colnames(data_grid_matrix)

data_permut_check <- melt(data.table(data_permut, keep.rownames = TRUE), id.vars = "rn")[value==1][, .(rn, variable)]
data_permut_check <- data_permut_check[data.design, on = .(rn==sample)]


data_y <- DGEList(counts = data_grid_matrix, 
									group = data_group, 
									genes = row.names(data_grid_matrix))

# data_keep <- filterByExpr(data_y, data_group)
# this number should be equivalent to the number of T0s
data_keep <- rowSums(cpm(data_y) > 0.5) >= 10

data_y <- data_y[data_keep, , keep.lib.sizes = FALSE]
data_y <- calcNormFactors(data_y)
data_y <- estimateDisp(data_y, data_permut)

plotBCV(data_y)

data_fit <- glmQLFit(data_y, data_permut, robust = TRUE)

plotQLDisp(data_fit)

data_CPM <- cpm(data_y, prior.count = 1)

colnames(data_CPM) <- factor(data.design[,  paste(drug, timing, batch, rep, sep = "_")])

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


to_plot_title <- paste("CPM correlations")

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

aba_genome <- aba_bed[aba_key[, .(spacer, type, locus_tag)], on = .(locus_tag)]

#make sure your sample names don't have spaces or periods
colnames(data_permut) <- gsub("\\.", "_", colnames(data_permut))
colnames(data_permut) <- gsub(" ", "_", colnames(data_permut))
colnames(data_permut) <- gsub("-", "_", colnames(data_permut))

#put your condition comparisons here
contrast_levels <- c("none_T2_1b - none_T0_2",
										 "daptomycin_T2_2 - none_T2_1b",
										 #"nalidixic_acid_T2_2 - none_T2_1b",
										 "tigecycline_T2_2 - none_T2_1b",
										 "trimethoprim_T2_2 - none_T2_1b",
										 "none_T2_3 - none_T0_3",
										 #"actinomycinD_T2_3 - none_T2_3",
										 "chlorhexidine_T2_3 - none_T2_3",
										 "D_cycloserine_T2_3 - none_T2_3",
										 "imipenem_T2_3 - none_T2_3",
										 "none_T2_3 - none_T0_4",
										 "mupirocin_T2_4 - none_T2_3",
										 "myricetin_T2_4 - none_T2_3",
										 "novobiocin_T2_4 - none_T2_3",
										 "amikacin_T2_1 - none_T2_1a",
										 "cefaclor_T2_1 - none_T2_1a",
										 #"colistin_T2_11 - none_T2_11",
										 "fosfomycin_T2_1 - none_T2_1a",
										 "mecillinam_T2_1 - none_T2_1a",
										 #"minocycline_T2_11 - none_T2_11",
										 "none_T2_1a - none_T0_1",
										 "none_T2_11 - none_T0_11",
										 #"polymyxin_b_T2_1 - none_T2_1a",
										 "tetracycline_T2_1 - none_T2_1a")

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

setorder(median_melted_results, FDR)

################################################################################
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
melted_results <- curated_names %>% inner_join(melted_results, by = c("AB19606" = "locus_tag"))
median_melted_results <- curated_names %>% inner_join(median_melted_results, by = c("AB19606" = "locus_tag"))
################################################################################

median_melted_results[, gene_name_stylized := paste0("italic('", unique_name, "')")]



filter_optimized_results_LFC <- data.table::dcast(median_melted_results, AB19606 + gene_name + type  ~ condition , value.var = "medLFC")
filter_optimized_results_FDR <- data.table::dcast(median_melted_results, AB19606 + gene_name + type  ~ condition , value.var = "FDR")

#putting in columns for the string names
string_results_LFC <- curated_names[filter_optimized_results_LFC, on = .(AB19606 == AB19606)]
string_results_FDR <- curated_names[filter_optimized_results_FDR, on = .(AB19606 == AB19606)]

#write results to .tsv files
#fwrite(string_results_LFC, "string_results_LFC.tsv", sep = "\t")
#fwrite(string_results_FDR, "string_results_FDR.tsv", sep = "\t")

################################################################################

CL2682 <- fread('CL2687.tsv') #Cell wall biogenesis/degradation, and Cell Wall/PG
map03010 <- fread('map03010.tsv') #Ribosome, why is rplY and rpmB not being painted in plots?
LPS <- fread('LPS.tsv')
NADH <- fread('NADH.tsv')
GO0004812 <- fread('GO0004812.tsv') #Aminoacyl-tRNA synthetase, GO

melted_results[AB030 %in% CL2682$AB030, Pathway := "Cell Wall/PG"]
melted_results[AB030 %in% map03010$AB030, Pathway := "Ribosome"]
melted_results[AB030 %in% LPS$AB030, Pathway := "LPS"]
melted_results[AB030 %in% NADH$AB030, Pathway := "NADH"]
melted_results[AB030 %in% GO0004812$AB030, Pathway := "tRNA Ligase"]


median_melted_results[AB030 %in% CL2682$AB030, Pathway := "Cell Wall/PG"]
median_melted_results[AB030 %in% map03010$AB030, Pathway := "Ribosome"]
median_melted_results[AB030 %in% LPS$AB030, Pathway := "LPS"]
median_melted_results[AB030 %in% NADH$AB030, Pathway := "NADH"]
median_melted_results[AB030 %in% GO0004812$AB030, Pathway := "tRNA Ligase"]

################################################################################

#Volcano plots

melted_results %>% 
	mutate(
		condition = gsub("_([0-9]_)?[0-9]{1,}", "", condition),
		condition = gsub("_", " ", condition),
		condition = factor(condition, levels = unique(condition))) %>%
	ggplot(aes(x = LFC, y = FDR)) + 
	geom_point(
		aes(colour = Pathway), 
		size = 0.5) + 
	geom_point(
		data = . %>% filter(!is.na(Pathway)), 
		aes(colour = Pathway), 
		size = 1) + 
	geom_hline(yintercept = 0.01,
						 linetype = "dashed",
						 color = "red") +
	geom_vline(xintercept = 0,
						 linetype = "dotted",
						 color = "black") +
	scale_y_continuous(trans = reverse_trans() %of% log10_trans()) +
	theme_ipsum_rc() +
	theme(legend.position = "bottom") + facet_wrap("condition") +
	scale_color_viridis(
		discrete = T,
		alpha = 0.35,
		na.value = "grey", 
		direction = -1) +
	labs(
		title = bquote(bolditalic("Acinetobacter baumannii") ~ bold("Volcano Plots")), 
		subtitle = "LogFC fitness effects and confidence",
		parse = TRUE) -> p

print(p)

median_melted_results %>% 
	filter(condition %like% "mupirocin" & type == "perfect") %>% 
	arrange(AB19606) %>% 
	mutate(`Locus Tag Position` = factor(AB19606, levels = unique(AB19606))) %>% 
	mutate(`Locus Tag Position` = 1:n()) %>% 
	arrange(type) %>% 
	ggplot(aes(x = `Locus Tag Position`, y = medLFC)) +
	geom_hline(
		data = . %>% filter(unique_name == "ileS"),
		aes(yintercept = medLFC),
		colour = "red",
		lty = "dashed") +
	geom_point(
		data = . %>% filter(is.na(Pathway)), 
		aes(fill = Pathway, size = -log10(FDR)),
		shape = 21,
		colour = "black",
		alpha = 0.5) + 
	geom_point(
		data = . %>% filter(!is.na(Pathway)), 
		aes(fill = Pathway, size = -log10(FDR)),
		shape = 21,
		colour = "black") + 
	theme_ipsum_rc() + 
	geom_label_repel(
		data = . %>% filter(Pathway %like% "tRNA" | unique_name %like% "zip" | unique_name %like% "pha" | unique_name == "glmS"), 
		aes(label = gene_name_stylized), 
		parse = TRUE) + 
	scale_fill_viridis(
		discrete = T,
		alpha = 0.75,
		na.value = "grey", 
		direction = -1) +
	labs(
		title = bquote(bolditalic("Acinetobacter baumannii") ~ bold("Gene Sensitivity by Pathway")), 
		subtitle = "Fitness effects beyond induction in Mupirocin",
		parse = TRUE) +
	guides(
		size = "none",
		fill = guide_legend(override.aes = list(size = 10))) -> p

print(p)