library(Seurat)
library(ggplot2)
library(plyr)
library(dplyr)

current = getwd()
folder = "3_process_scTCR"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

RNA_TCR_s <- readRDS(file = paste0("inputs/",folder,"/MIS-C_Zhang_Hao_et_al_TCR_CLEANED.rds"))

## most abundant TCR V-name pairings across cell types
RNA_TCR_s <- RNA_TCR_s@meta.data
RNA_TCR_s <- subset(RNA_TCR_s, chain %in% c("TRA;TRA;TRB", "TRA;TRB", "TRA;TRB;TRB"))
length(unique(RNA_TCR_s$V.name)) ## 11617

## get a TCR lists
TCRs <- c("TRA;TRA;TRB", "TRA;TRB", "TRA;TRB;TRB")
dat <- RNA_TCR_s
dat <- subset(dat, select = c(sample_ID, individual, chain, V.name))
dat$V.name <- gsub("/","_",dat$V.name)
dat <- subset(dat, chain %in% TCRs)

## get TCR list by sample
samples <- unique(dat$sample_ID)

TCR_lists <- list()
for(i in 1:length(samples)){

	sample_i <- samples[i]
	dat_i <- subset(dat, sample_ID %in% sample_i)

	TCR_lists[[i]] <- unique(dat_i$V.name)
	names(TCR_lists)[i] <- sample_i
}

## get relaxed sharing list -- TCRs that are shared in > 80% of the samples (n > 28)
TCR_all <- Reduce(union, TCR_lists)

shared_TCRs_relaxed <- c()
for(i in 1:length(TCR_all)){

	TCR_i <- TCR_all[i]
	TCR_y_n <- lapply(TCR_lists, function(ch) grep(paste0(TCR_i), ch))
	n_samples <- as.numeric(table(sapply(TCR_y_n, function(x) length(x) > 0))["TRUE"])

	if(n_samples >= 28){
		shared_TCRs_relaxed <- c(shared_TCRs_relaxed, TCR_i)
	}
}

write.table(shared_TCRs_relaxed, paste0("outputs/",folder,"/shared-intersect_TCRs_RELAXED.txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)


