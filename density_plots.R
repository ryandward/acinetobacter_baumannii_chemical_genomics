source("counter.R")

confidence = 0.9

p_load(pracma, data.table, ggplot2, ggthemr)

########################################################################################
######################################################################################
# extract information from other data.tables to give context to the conditions
# cross-join between unique samples and the unique groups of spacers
# i.e. samples of grouped /x c(controls, knockdowns)

condition_densities <- 
	data.table(
		merge(
			CPM_melted[, unique(sample)], 
			CPM_melted[, unique(type)]))

# the results of a crossjoin are called x and y
# change the names x and y to something more meaningful

setnames(condition_densities, c("x", "y"), c("sample", "type"))

# !! coincidentally, crossjoins give x and y columns and so do density plots
# !! the two groups of x and y columns are COMPLETELY unrelated
# generate NAs in x and y column to create a prototype table

condition_densities[, `:=`(x = NA, y = NA)]

########################################################################################
# quick, thorough, but complex method to generate density plots from all samples 
# run through every "sample" to generate a points for a density plot

for (i in condition_densities[, unique(sample)]) {
	
	for (j in condition_densities[sample == i, unique(`type`)]) {
		
		condition__ <- CPM_melted[sample == i, unique(condition)]
		
		density__ <- density(
			CPM_melted[sample == i & type == j, log2(CPM)], 
			from = CPM_melted[!is.na(log2(CPM)) & !is.infinite(log2(CPM)) & condition == condition__, min(log2(CPM))], 
			to =   CPM_melted[!is.na(log2(CPM)) & !is.infinite(log2(CPM)) & condition == condition__, max(log2(CPM))])
		
		density__ <- data.table(sample = i, type = j, x = density__$x, y = density__$y)
		
		condition_densities <- merge(condition_densities, density__, all.y = TRUE, all.x = TRUE)
		
		rm(density__)
		rm(condition__)
	}
}

condition_densities <- condition_densities[complete.cases(condition_densities)]

condition_densities <- 
	condition_densities[CPM_melted[, .(
		condition = unique(condition)),
		by = .(sample)], 
		on = .(sample)]

condition_densities_summary <- 
	condition_densities[
		!is.na(condition), 
		.(
			mean_Y = mean(y),
			sd_Y = pracma::std(y),
			.N,
			sem_Y = pracma::std(y)/sqrt(.N - 1)),
		by = .(type, condition, x)]

# create a data.table summarizing the samples across conditions

condition_densities_summary[is.nan(sd_Y), `:=`(sd_Y = 0, sem_Y = 0)]

condition_densities_summary$CI_lower <- condition_densities_summary$mean_Y + qt((1 - confidence)/2, df = condition_densities_summary$N - 1)*condition_densities_summary$sem_Y

condition_densities_summary$CI_upper <- condition_densities_summary$mean_Y - qt((1 - confidence)/2, df = condition_densities_summary$N - 1)*condition_densities_summary$sem_Y

condition_densities_summary[is.na(CI_lower), CI_lower := mean_Y]

########################################################################################

for (i in condition_densities_summary[, unique(condition)]) {
	
	for (j in condition_densities_summary[, unique(type)]) {
		
		if (j == "control") {plot_shade = "blue"}
		if (j == "mismatch") {plot_shade = "green"}
		if (j == "perfect") {plot_shade = "red"}
		
		
		plot_object <- 
			ggplot(
				condition_densities_summary[condition == i & type == j], 
				aes(x = x, y = mean_Y)) +
			geom_line(
				data = condition_densities[condition == i & type == j], 
				aes(x = x, y = y, group = sample), 
				color = "dark grey") +
			geom_line(
				size = 1.5, 
				alpha = 0.5, 
				color = "black") +
			geom_ribbon(
				aes(ymin = CI_lower, ymax = CI_upper),
				fill = plot_shade, 
				alpha = 0.5) + 
			xlim(
				condition_densities_summary[condition == i, min(x)], 
				condition_densities_summary[condition == i, max(x)]) +
			ylim(
				condition_densities_summary[condition == i, min(CI_lower, na.rm = T)], 
				condition_densities_summary[condition == i, max(CI_upper, na.rm = T)]) +
			ggtitle(
				bquote(Log[2] ~ CPM. ~ bold(.(i)) ~ italic(.(j)) ~ guides. ~ .(confidence) ~ confidence. )) +
			xlab(
				bquote(Log[2] ~ counts ~ per ~ million)) +
			ylab("Density")
		
		ggthemr("flat")
		print(plot_object)
		ggthemr_reset()
		
	}
}

