# source("counter.R")
source("counter_t0_quadruplicate.R")

confidence = 0.95

p_load(pracma, data.table, ggplot2, ggthemr)

########################################################################################
######################################################################################
# extract information from other data.tables to give context to the conditions
# cross-join between unique samples and the unique groups of spacers
# i.e. samples of grouped /x c(controls, knockdowns)

sample_densities <- 
	data.table(
		merge(
			CPM_melted[, unique(sample)], 
			CPM_melted[, unique(type)]))

# the results of a crossjoin are called x and y
# change the names x and y to something more meaningful

setnames(sample_densities, c("x", "y"), c("sample", "type"))

# !! coincidentally, crossjoins give x and y columns and so do density plots
# !! the two groups of x and y columns are COMPLETELY unrelated
# generate NAs in x and y column to create a prototype table

sample_densities[, `:=`(x = NA, y = NA)]

########################################################################################
# quick, thorough, but complex method to generate density plots from all samples 
# run through every "sample" to generate a points for a density plot

for (i in sample_densities[, unique(sample)]) {
	
	for (j in sample_densities[sample == i, unique(`type`)]) {
		
		condition__ <- CPM_melted[sample == i, unique(condition)]
		
		density__ <- density(
			CPM_melted[sample == i & type == j, log2(CPM)], 
			from = CPM_melted[!is.na(log2(CPM)) & !is.infinite(log2(CPM)) & condition == condition__, min(log2(CPM))], 
			to =   CPM_melted[!is.na(log2(CPM)) & !is.infinite(log2(CPM)) & condition == condition__, max(log2(CPM))])
		
		density__ <- data.table(sample = i, type = j, x = density__$x, y = density__$y)
		
		sample_densities <- merge(sample_densities, density__, all.y = TRUE, all.x = TRUE)
		
		rm(density__)
		rm(condition__)
	}
}

sample_densities <- sample_densities[complete.cases(sample_densities)]

sample_densities <- 
	sample_densities[CPM_melted[, .(
		condition = unique(condition)),
		by = .(sample)], 
		on = .(sample)]

condition_densities <- 
	sample_densities[
		!is.na(condition), 
		.(
			mean_Y = mean(y),
			sd_Y = pracma::std(y),
			.N,
			sem_Y = pracma::std(y)/sqrt(.N - 1)),
		by = .(type, condition, x)]

# create a data.table summarizing the samples across conditions

condition_densities[is.nan(sd_Y), `:=`(sd_Y = 0, sem_Y = 0)]

condition_densities$CI_lower <- condition_densities$mean_Y + qt((1 - confidence)/2, df = condition_densities$N - 1)*condition_densities$sem_Y

condition_densities$CI_upper <- condition_densities$mean_Y - qt((1 - confidence)/2, df = condition_densities$N - 1)*condition_densities$sem_Y

condition_densities[is.na(CI_lower), CI_lower := mean_Y]

########################################################################################

for (i in condition_densities[, unique(condition)]) {
	
	for (j in condition_densities[, unique(type)]) {
		
		if (j == "control")  {plot_shade = "blue"}
		if (j == "mismatch") {plot_shade = "green"}
		if (j == "perfect")  {plot_shade = "red"}
		
		
		plot_object <- 
			ggplot(
				condition_densities[condition == i & type == j], 
				aes(x = x, y = mean_Y)) +
			geom_line(
				data = sample_densities[condition == i & type == j], 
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
				condition_densities[condition == i, min(x)], 
				condition_densities[condition == i, max(x)]) +
			ylim(
				condition_densities[condition == i, min(CI_lower, na.rm = T)], 
				condition_densities[condition == i, max(CI_upper, na.rm = T)]) +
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

