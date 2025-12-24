library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)
library(wrapr)
library(ggpubr)
library(mgsub)

current = getwd()
folder = "6_TCR_analysis"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

out_dir <- paste0("outputs/",folder,"/")

## read in data
dat_all <- readRDS("inputs/3_process_scTCR/MIS-C_Zhang_Hao_et_al_TCR_CLEANED.rds")
dat <- dat_all@meta.data
outlier <- c("BT-MISC-06_acute","Zhang-1046_acute","Zhang-1061_acute")
dat <- subset(dat, !sample_ID %in% outlier)

TCRs <- list("TRA;TRB_ALL" = c("TRA;TRB"))

# TCRs that are shared in > 80% of the samples
shared_TCRs <- read.table(paste0("inputs/",folder,"/shared-intersect_TCRs_RELAXED.txt"), header = FALSE)$V1
pval_outs_f <- c() 

for(j in 1:length(TCRs)){

	TCR_j <- names(TCRs)[j]
	TCR_subset_j <- TCRs[[j]]

	## keep in meta data
	dat_j <- subset(dat, chain %in% TCR_subset_j)
	dat_j <- subset(dat_j, select = c(sample_ID, individual, experiment_batch, phase, timepoint, follow_months, tp_collapse, chain, V.name))
	dat_j$V.name <- gsub("/","_",dat_j$V.name)
	samples <- unique(dat_j$sample_ID)

	## subset on shared TCRs
	dat_j <- subset(dat_j, V.name %in% shared_TCRs)

	## set up meta data
	meta <- subset(dat_j, select = c(sample_ID, individual, experiment_batch, phase, timepoint, tp_collapse, follow_months))
	meta <- meta[!duplicated(meta$sample_ID), ]

	## loop through each sample
	for(i in 1:length(samples)){

		sample_i <- samples[i]
		df_i <- subset(dat_j, sample_ID %in% sample_i)

		## subset on pairs and keep as pairs
		df_collapse <- subset(df_i, select = c(sample_ID, V.name))
		names(df_collapse)[2] <- "V_name"

		## no matter what the D and J genes are, collapse the V genes into common ones
		df_collapse$Clones <- 1
		df_collapse <- aggregate(df_collapse$Clones, by = list(V_name = df_collapse$V_name), FUN = sum)
		colnames(df_collapse) <- c("V_name","gene_usage_N")

		## add in missing TCRs as 0's
		V_name_0s <- shared_TCRs[!shared_TCRs %in% df_collapse$V_name]
		V_name_0s_df <- as.data.frame(V_name_0s)
		V_name_0s_df$gene_usage_N <- 0
		colnames(V_name_0s_df)[1] <- "V_name"

		## bind
		df_collapse <- rbind(df_collapse, V_name_0s_df)

		## get proportion of each clonotype among the TRA/B genes
		total <- sum(df_collapse$gene_usage_N)
		df_collapse$gene_usage_Prop <- (df_collapse$gene_usage_N / total) * 100

		df_collapse$sample_ID <- paste0(sample_i)
		df_collapse <- subset(df_collapse, select = c(sample_ID, V_name, gene_usage_N, gene_usage_Prop))

		if(i == 1){
			outs <- df_collapse
		}else{
			outs <- rbind(outs, df_collapse)
		}
	}

	## merge in meta data
	outs_meta <- join(outs, meta, by = "sample_ID", type = "left")
	write.csv(outs_meta, paste0(out_dir,"summary_TCR_usage-Shared-",TCR_j,"_with-metadata.csv"), quote = FALSE, row.names = FALSE)

	for(i in 1:length(shared_TCRs)){

		V_chain_i <- shared_TCRs[i]
		Vchain_df <- subset(outs_meta, V_name %in% V_chain_i)

		## p-val on phase
		pval_outs <- wilcox.test(gene_usage_Prop ~ phase,  data = subset(Vchain_df, phase %in% c("control","acute")))$p.value
		pval_outs <- as.data.frame(pval_outs)
		pval_outs$V_chain <- paste0(V_chain_i)

		if(i == 1){
			pval_outs_f <- pval_outs
		}else{
			pval_outs_f <- rbind(pval_outs_f, pval_outs)
		}
	}

	## subset acute/control and add col if significant
	pval_acute <- pval_outs_f[c(2,1)]
	colnames(pval_acute)[2] <- "p"
	pval_acute$p_0.05 <- ifelse(pval_acute$p <= 0.05, "Y","")
	pval_acute$p_0.10 <- ifelse(pval_acute$p <= 0.10, "Y","")
	
	write.csv(pval_acute, paste0(out_dir, "p-vals_wilcox-",TCR_j,"_SIGNIF.csv"), quote = FALSE)
}

dim(subset(pval_acute, p_0.05 %in% "Y")) ## 29
dim(subset(pval_acute, p_0.10 %in% "Y")) ## 57

