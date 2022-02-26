require('pacman');
p_load(data.table)

dcast(aba_key[data_grid_remelted[data_design, on = .(sample)], on = .(spacer)][locus_tag == 'GO593_00515'][, .(offset, y_pred, spacer, type, locus_tag, count, rep, sample = paste(drug, timing, batch))], spacer + offset + type + rep ~ sample, value.var = "count")

forensics <- data_grid_remelted[aba_key[, .(spacer, type, offset, y_pred)][data.table(data.matrix(data_keep), keep.rownames = "spacer")[spacer %in% aba_key[locus_tag == "GO593_00515"]$spacer], on = .(spacer)], on = .(spacer)]
forensics[, keep := V1]
forensics[, V1 := NULL]

forensics <- forensics[data_design, on = .(sample)]

forensics <- dcast(forensics, spacer + offset + type +  keep ~ drug + timing + batch + rep, value.var = "count")

clipr::write_clip(forensics)
