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
vdjdb <- read.csv(paste0("inputs/",folder,"/VDJdb_whole_database.csv"))

## load TCRs of interest 
interest <- read.csv(paste0("inputs/",folder,"/TCRexpansions_SARS-CoV-2_epitopes.csv"))$x

for(i in 1:length(interest)){

	TCR_i <- interest[i]
	vdjdb_i <- subset(vdjdb, V.name %in% TCR_i)

	pathology <- vdjdb_i$Pathology
	pathology <- all(c("HomoSapiens", "SARS-CoV-2") %in% pathology)

	if(pathology == TRUE){
		genes <- subset(vdjdb_i, Pathology %in% "HomoSapiens")$Epitope.gene
	}

	if(i == 1){
		out <- c(TCR_i, pathology)
		genes_out <- c(genes)
	}else{
		out_i <- c(TCR_i, pathology)
		out <- rbind(out, out_i)
		genes_out <- c(genes_out, genes)
	}
}

out <- as.data.frame(out)
colnames(out) <- c("TCR","AutoAg_epitope")
table(out$AutoAg_epitope)["TRUE"]
write.csv(subset(out, AutoAg_epitope == TRUE)$TCR, paste0(out_dir,"TCRexpansions_SARS-CoV-2andAutoAg_epitopes.csv"))

## SARS_CoV2 & autoimmune
real_perc <- as.numeric(table(out$AutoAg_epitope)["TRUE"])/nrow(out)

## list of which ones
genes_out <- unique(genes_out)
genes_out <- genes_out[!genes_out %in% c("Synthetic","ZNT8")]
genes_out <- mgsub(genes_out, c("p53","PGT","IGRP"), c("TP53","SLCO2A1","G6PC2")) 
length(genes_out) ## 17 autoimmune genes

## now we do the permutations
## of the TCRs that recognize SARS-CoV-2, how many also recognize autoantigens?
SARSCoV2_TCRs <- unique(subset(vdjdb, Pathology %in% "SARS-CoV-2")$V.name) ## 1270 TCRs

## randomly sample 19 TCRs from the background of TCRs detected and test how many also recognize autoantigen epitopes
n_perm <- 1000
set.seed(2024)
for(i in 1:n_perm){

	## sample 19 TCRs at random
	TCRs_random <- sample(SARSCoV2_TCRs, size = length(interest))

	for(j in 1:length(TCRs_random)){

		TCR_random_i <- TCRs_random[j]
		vdjdb_j <- subset(vdjdb, V.name %in% TCR_random_i)
		pathology <- vdjdb_j$Pathology
		pathology <- all(c("HomoSapiens", "SARS-CoV-2") %in% pathology)

		if(j == 1){
			out <- c(TCR_random_i, pathology)
		}else{
			out_j <- c(TCR_random_i, pathology)
			out <- rbind(out, out_j)
		}
	}

	out <- as.data.frame(out)
	colnames(out) <- c("TCR","AutoAg_epitope")
	perm_perc <- as.numeric(table(out$AutoAg_epitope)["TRUE"]) / length(interest)
	if(is.na(perm_perc) == TRUE){perm_perc <- 0}

	if(i == 1){
		permutations <- c(perm_perc)
	}else{
		permutation_i <- c(perm_perc)
		permutations <- rbind(permutations, permutation_i)
	}

	if(i %% 100 == 0){print(i)}
}

dim(permutations)

## p-values were computed by evaluating the number of permutations in which the null percentage was greater than or equal to the observed percentage divided by the number of total permutations (n = 1,000)

permutations <- as.data.frame(permutations)
colnames(permutations) <- c("null_autoantigen")
permutations$pval <- ifelse(permutations$null_autoantigen >= real_perc, TRUE, FALSE)
table(permutations$pval)

p <- as.numeric(table(permutations$pval)["TRUE"])/n_perm ## 0.006

plot <- ggplot() +
			geom_density(data = permutations, aes(null_autoantigen), color = NA, fill = "#95AAD3", alpha = 0.3, adjust = 2) +
			geom_vline(data = permutations, aes(xintercept = real_perc), color = "#718dc4", linetype = "dashed", size = 0.7) +
			scale_fill_manual(values = c("#0044d0")) +
			theme_bw() +
			ggtitle(paste0("p = ",p)) +
			theme(plot.title = element_text(size = 10),
				  axis.title.x = element_text(size = 10),
				  axis.title.y = element_text(size = 10),
				  axis.text.x = element_text(size = 9),
				  axis.text.y = element_text(size = 9), 
				  panel.grid.minor = element_blank(),
				  panel.grid.major = element_blank(),
				  panel.border = element_rect(colour = "black", fill = NA, size = 0.5),
				  legend.title = element_blank(),
				  legend.position = "none") +
			scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
			xlab("% autoag epitopes")

pdf(paste0(out_dir,"AutoAg_enrichment.pdf"), width = 3, height = 2.5)
print(plot)
dev.off()


