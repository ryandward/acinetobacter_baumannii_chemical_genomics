source("counter.R")

p_load(ggthemr)

lps_enrichment <- fread("abw00540.txt", header = FALSE, col.names = c("AB030"))
NADH_enrichment <- fread("CL:850.txt", header = FALSE, col.names = c("AB030"))
#############################################################################
# prepare data for volcano plots

to_plot <- median_melted_results[condition == "colistin_T2_11 - none_T2_11"]

to_plot[FDR < 0.01, Significance := "FDR < 0.01"]
to_plot[FDR < 0.001, Significance := "FDR < 0.001"]
to_plot[FDR < 0.0001, Significance := "FDR < 0.0001"]

to_plot[AB030 %in% lps_enrichment[, AB030], Pathway := "LPS Biosynthesis"]
to_plot[AB030 %in% NADH_enrichment[, AB030], Pathway := "NADH Biosynthesis"]

to_plot[!AB030 %in% lps_enrichment[, AB030], index := .I, by = .(type)]
to_plot[index <= 10, `Hits` := "Top ten (Non-LPS)"]

################################################################################
# First plot. Colors for FALSE DISCOVERY RATE GRADIENTS

plot_object <- 
	ggplot(
		data = to_plot, 
		aes(x = medLFC, y = -log10(FDR))) +
	geom_point(
		aes(color = type), size = 2) +
	scale_color_manual(values = c("blue", "green", "red")) +
	xlim(
		to_plot[, min(medLFC)], to_plot[, max(medLFC)]) +
	ylim(
		to_plot[, min(-log10(FDR))], to_plot[, max(-log10(FDR))]) +
	ggtitle(bquote(italic(Acinetobacter~baumannii) ~ bold(Colistin) ~ t[2])) +
	theme(
		plot.title = element_text(size = 16),
		axis.text = element_text(size = 14, color = "black"),
		axis.title = element_text(size = 14, color = "black"),
		legend.text = element_text(size = 14, color = "black"),
		legend.title = element_text(size = 14, color = "black"),
		legend.position = "bottom") + 
	geom_hline(
		yintercept = 2, 
		linetype = "dashed", 
		color = "red") 

ggthemr("flat")
print(plot_object)
ggthemr_reset()

################################################################################
# Second plot. Pathway i.e. purine enrichment

plot_object <- 
	ggplot(
		data = to_plot[type == "mismatch"], 
		aes(x = medLFC, y = -log10(FDR))) +
	geom_point(
		aes(color = Pathway), size = 2) +
	xlim(
		to_plot[type == "mismatch", min(medLFC)], to_plot[type == "mismatch", max(medLFC)]) +
	ylim(
		to_plot[type == "mismatch", min(-log10(FDR))], to_plot[type == "mismatch", max(-log10(FDR))]) +

	ggtitle(bquote(italic(Acinetobacter~baumannii) ~ bold(Colistin) ~ t[2]))+
	theme(
		plot.title = element_text(size = 16),
		axis.text = element_text(size = 14, color = "black"),
		axis.title = element_text(size = 14, color = "black"),
		legend.text = element_text(size = 14, color = "black"),
		legend.title = element_text(size = 14, color = "black"),
		legend.position = "bottom") + 
	geom_label_repel(
		data = to_plot[!is.na(Pathway) & type == "mismatch"],
		aes(label = gene_name_stylized),
		size = 5,
		box.padding = unit(0.5, "lines"),
		point.padding = unit(0.5, "lines"),
		max.iter = 500,
		max.overlaps = 100,
		parse = TRUE) +
	geom_hline(
		yintercept = 2, 
		linetype = "dashed", 
		color = "red")


ggthemr("flat")
print(plot_object)
ggthemr_reset()

################################################################################