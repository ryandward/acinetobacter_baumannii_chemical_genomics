source("counter.R")

for(i in unique(median_melted_results$condition)){

	to_plot <- median_melted_results[condition == i & type == "mismatch"]
	
	to_plot[FDR < 0.01, Significance := "FDR < 0.01"]
	to_plot[FDR < 0.001, Significance := "FDR < 0.001"]
	to_plot[FDR < 0.0001, Significance := "FDR < 0.0001"]
	
	to_plot[AB030 %in% lps_enrichment[, AB030], Pathway := "LPS Biosynthesis"]
	to_plot[AB030 %in% NADH_enrichment[, AB030], Pathway := "NADH Biosynthesis"]
	
	to_plot[!AB030 %in% lps_enrichment[, AB030] & !AB030 %in% NADH_enrichment[, AB030] & medLFC > 0, index := .I, by = .(type)]
	to_plot[index <= 15, `Hits` := "Top 15 Positive LFC (Non LPS/NADH)"]
	

################################################################################
# Pathway enrichment

	
	plot_object <- 
		ggplot(
			data = to_plot, 
			aes(x = medLFC, y = -log10(FDR))) +
		geom_point(
			aes(color = Pathway), size = 2) +
		xlim(
			to_plot[, min(medLFC)], to_plot[, max(medLFC)]) +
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
			color = "red") +
		geom_vline(
			xintercept = 0, 
			color = "black",
			lwd = 1.5) +
		geom_label_repel(
			data = to_plot[!is.na(Pathway) & type == "mismatch"],
			aes(label = gene_name_stylized),
			size = 5,
			nudge_y = 1,
			segment.curvature = -0.1,
			segment.ncp = 3,
			segment.angle = 20,
			box.padding = unit(0.5, "lines"),
			point.padding = unit(0.5, "lines"),
			max.iter = 5000,
			max.overlaps = 25,
			parse = TRUE) +
		ggtitle(bquote(italic(Acinetobacter~baumannii) ~ bold(mismatch) ~ "guides in" ~ bold(.(i)) ~ t[2]))
	
	ggthemr("flat")
	print(plot_object)
	ggthemr_reset()
	
	# Top non-pathway hits
	
	
	plot_object <- 
		ggplot(
			data = to_plot, 
			aes(x = medLFC, y = -log10(FDR))) +
		geom_point(
			aes(color = Hits), size = 2) +
		xlim(
			to_plot[, min(medLFC)], to_plot[, max(medLFC)]) +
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
			color = "red") +
		geom_vline(
			xintercept = 0, 
			color = "black",
			lwd = 1.5) +
		geom_label_repel(
			data = to_plot[!is.na(Hits) & type == "mismatch"],
			aes(label = gene_name_stylized),
			size = 5,
			nudge_y = 1,
			segment.curvature = -0.1,
			segment.ncp = 3,
			segment.angle = 20,
			box.padding = unit(0.5, "lines"),
			point.padding = unit(0.5, "lines"),
			max.iter = 5000,
			max.overlaps = 25,
			parse = TRUE) +
		ggtitle(bquote(italic(Acinetobacter~baumannii) ~ bold(mismatch) ~ "guides in" ~ bold(.(i)) ~ t[2]))
	
	ggthemr("flat")
	print(plot_object)
	ggthemr_reset()

}
