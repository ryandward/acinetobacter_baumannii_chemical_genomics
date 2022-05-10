require('pacman');

p_load(tidyverse, ggplot2, data.table, ggrepel, hrbrthemes, viridis, ggallin)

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

data <- fread(
	"round3/combinedstats.csv",
	col.names = c(
		"spacer",
		"count",
		"sample"))

aba_key <- fread("aba_key.tsv")

data_design <- fread(
	"round3/combined_experimental_design.tsv",
	na.strings = c("NA"))

data <- data[sample %in% data_design$sample]

##########################################################################################

generate_breaks = function(x, n, center = F) {
	
	if (center) {
		m = max(abs(c(min(x, na.rm = T), max(x, na.rm = T))))
		res = seq(-m, m, length.out = n + 1)}
	
	else {
		res = seq(min(x, na.rm = T), max(x, na.rm = T), length.out = n + 1)}
	
	return(res)
}

##########################################################################################

setorder(data, sample)
setorder(data_design, sample)

#give the samples a cool name
data_design[
	, sample_name := paste(drug, dose, timing, paste0("B",batch), paste0("R",rep))]

data_design[
	, condition := paste(drug, dose, timing, paste0("B",batch))]

# get rid of the 0ng/uL for none samples
data_design[
	sample_name %like% "none 0",
	sample_name := gsub("none 0", "none", sample_name)]

data_design[
	condition %like% "none 0",
	condition := gsub("none 0", "none", condition)]

# set index order in the design table, since it's short.
# mixedsort will do 1ABJT1, 1ABJT2 ... etc
data_design = data_design[mixedsort(sample), on = .(sample)]

# generate an index based on the order
data_design[, index := .I]

# put the index onto the data 
data[, index := data_design[.SD, on = .(sample)]$index]

# also, the sample_name onto the data 
data[, sample_name := data_design[.SD, on = .(sample)]$sample_name]

setorder(data, index)
setorder(data_design, index)

data_grid <- data.table::dcast(
	data, 
	spacer ~ sample_name,
	value.var = "count", 
	fill = 0)

data_grid_remelted <- melt(
	data_grid, 
	variable.name = "sample_name", 
	value.name = "count",
	id.vars = c('spacer'))

################################################################################
# Check for Data Integrity in naming scheme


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

plot_colors <- c(
	colorRampPalette(c("#ba000d", "white"))(break_halves)[-break_halves],
	colorRampPalette(c("white", "#007ac1"))(break_halves)[-c(1, break_halves)])

plot_colors <-
	colorRampPalette(c("white", "#007ac1"))(break_halves * 2 - 1)[-c(1, break_halves)]


to_plot_title <- paste("Count Sample Correlations (Ward, Canberra)")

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
	clustering_distance_rows = "canberra",
	clustering_distance_cols = "canberra"
)

print(to_plot)

################################################################################

################################################################################

data_grid_matrix <- data.matrix(data_grid[, -c("spacer")])

row.names(data_grid_matrix) <- data_grid$spacer

# get rid of the replicates, now this is the condition name
data_group <- data_design$condition

data_group <- factor(data_group, levels = unique(data_group))

data_permut <-  model.matrix( ~ 0 + data_group)

colnames(data_permut) <- levels(data_group)

rownames(data_permut) <- colnames(data_grid_matrix)

data_permut_check <- melt(
	data.table(
		data_permut, 
		keep.rownames = "sample_name"), 
	id.vars = "sample_name")[value == 1][, .(sample_name, variable)]

data_permut_check <- data_permut_check[data_design, on = .(sample_name)]


data_y <- DGEList(counts = data_grid_matrix, 
									group = data_group, 
									genes = row.names(data_grid_matrix))

# data_keep <- filterByExpr(data_y, data_group)
data_keep <- rowSums(cpm(data_y) > 0.5) >= nrow(data_permut_check[drug == "none" & timing == "T0"])

data_y <- data_y[data_keep, , keep.lib.sizes = FALSE]
data_y <- calcNormFactors(data_y)
data_y <- estimateDisp(data_y, data_permut)

plotBCV(data_y)

data_fit <- glmQLFit(data_y, data_permut, robust = TRUE)

plotQLDisp(data_fit)

data_CPM <- cpm(data_y, prior.count = 1)

colnames(data_CPM) <- colnames(data_grid_matrix)

################################################################################

aba_genome <- aba_bed[aba_key[, .(spacer, type, locus_tag)], on = .(locus_tag)]

colnames(data_permut) <- gsub("\\.", "_", colnames(data_permut))
colnames(data_permut) <- gsub(" ", "_", colnames(data_permut))
colnames(data_permut) <- gsub("-", "_", colnames(data_permut))

contrasts <- 
	data_design %>% 
	select(condition, batch, drug, dose, timing) %>%
	unique 

contrasts$condition <- gsub("\\.", "_", contrasts$condition)
contrasts$condition <- gsub(" ", "_", contrasts$condition)
contrasts$condition <- gsub("-", "_", contrasts$condition)

contrasts <- contrasts %>%
	group_by(batch) %>% 
	nest %>% 
	mutate(
		T0 = map(data, ~filter(.x, drug == "none" & timing == "T0")),
		induced = map(data, ~filter(.x, drug == "none" & timing != "T0"))) %>%
	mutate(
		data = map(data, ~filter(.x, drug != "none"))) %>%
	mutate(
		T0 = map_chr(T0, ~pluck(., "condition", .default = NA_character_)), 
		induced = map_chr(induced, ~pluck(., "condition", .default = NA_character_)))

contrasts <- contrasts %>% 
	mutate(
		induction = map2(induced, T0, ~paste(.x, .y, sep = " - ")),
		drug_including_induction = map2(data, T0, ~paste(.x$condition, .y, sep = " - ")),
		drug_beyond_induction = map2(data, induced, ~paste(.x$condition, .y, sep = " - ")))

contrast_levels <- c(
	contrasts %>% ungroup %>% select(induction) %>% unnest(induction) %>% pull,
	# contrasts %>% ungroup %>% select(drug_including_induction) %>% unnest(drug_including_induction) %>% pull,
	contrasts %>% ungroup %>% select(drug_beyond_induction) %>% unnest(drug_beyond_induction) %>% pull
	) %>%
	as_tibble %>% filter(!value %like% "NA") %>% pull

data_contrast <- makeContrasts(contrasts = contrast_levels, levels = data_permut)

########################

results_FDR <- aba_genome[, .(genes = unique(spacer))]
results_LFC <- aba_genome[, .(genes = unique(spacer))]

########################

for (i in 1:ncol(data_contrast)) {
	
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

plot_matrix <- melted_results %>% 
	mutate(
		condition = gsub("_[0-9]*_", " ", condition),
		condition = gsub("_", " ", condition)) %>%
	pivot_wider(id_cols = spacer, names_from = condition, values_from = LFC) %>% 
	select(-spacer) %>% data.matrix %>% cor 

breaks <- generate_breaks(plot_matrix, n = 1000, center = T)

plot_colors <- colorRampPalette(
	c("#ba000d", "white", "#007ac1"),
	interpolate = "spline")(1000)

plot_colors <- c(plot_colors[-1], "gray")

# plot_colors <-
# 	colorRampPalette(c("white", "#007ac1"))(break_halves * 2 - 1)[-c(1, break_halves)]


to_plot_title <- paste("LogFC Correlations (Ward, Canberra)")

to_plot <- pheatmap(
	plot_matrix,
	col = plot_colors,
	breaks = breaks,
	border_color = NA,
	cellwidth = 15,
	cellheight = 15,
	main = to_plot_title,
	angle_col = 315,
	show_rownames = TRUE,
	show_colnames = TRUE,
	clustering_method = "ward.D2",
	clustering_distance_rows = "canberra",
	clustering_distance_cols = "canberra")

print(to_plot)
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

melted_results %>% 
	filter(type == "perfect") %>%
	mutate(
		condition = gsub("_([0-9]_)?[0-9]{1,}", "", condition),
		condition = gsub("_", " ", condition),
		condition = factor(condition, levels = unique(condition))) %>%
	ggplot() + 
	geom_point(aes(x = LFC, y = FDR)) + 	
	geom_hline(yintercept = 0.01,
						 linetype = "dashed",
						 color = "red") +
	geom_vline(xintercept = 0,
						 linetype = "dotted",
						 color = "black") +
	scale_y_continuous(trans = scales::reverse_trans() %of% scales::log10_trans()) + 
	theme_ipsum_rc() +
	theme(legend.position = "bottom") + facet_wrap("condition") -> p

print(p)

