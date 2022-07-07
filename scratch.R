library(edgeR)
library(data.table)
library(tidyverse)
library(scales)

overall_stats <- fread(
	"overall_stats.tsv",
	col.names = c(
		"spacer",
		"count",
		"sample"
	))

design <- fread("ABA3_experimental_design.tsv")

aba_key <- fread("aba_key.tsv")

stats <- overall_stats %>% 
	inner_join(design) %>% 
	inner_join(aba_key) %>% 
	select(drug, dose, rep, spacer, type, batch, timing, count) %>% 
	pivot_wider(
		id_cols = c(spacer, type), 
		names_from = c(batch, drug, dose, timing, rep), 
		values_from = count, values_fill = 0)

stats.cpm <- stats %>% 
	select(-c(spacer, type)) %>% 
	data.matrix %>% 
	cpm %>% 
	as_tibble

stats.cpm <- stats %>% 
	select(spacer, type) %>% 
	cbind(stats.cpm)

stats.cpm %>% 
	pivot_longer(
		cols = -c(spacer, type), 
		names_to = c("batch", "drug", "dose", "timing", "rep"), 
		names_sep = "_", values_to = "cpm") %>%
	filter(timing == "T0") %>%
	unite("sample_group", c(batch, drug, dose, timing)) %>%
	ggplot(aes(x = cpm)) +
	geom_density(aes(fill = rep), alpha = 0.25) +
	facet_grid(facets = c("type", "sample_group")) +
	scale_x_continuous(trans = scales::pseudo_log_trans(base = 10), breaks = c(0, 10^(1:5)))

stats.cpm %>% 
	pivot_longer(
		cols = -c(spacer, type), 
		names_to = c("batch", "drug", "dose", "timing", "rep"), 
		names_sep = "_", values_to = "cpm") %>%
	filter(timing == "T2") %>%
	unite("sample_group", c(batch, drug, dose, timing)) %>%
	ggplot(aes(x = cpm)) +
	geom_density(aes(fill = rep), alpha = 0.25) +
	facet_grid(facets = c("type", "sample_group")) +
	scale_x_continuous(trans = scales::pseudo_log_trans(base = 10), breaks = c(0, 10^(1:5)))