library(limma)
library(edgeR)
library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)

current = getwd()
folder = "4_expression_modeling"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

## inputs
pseudobulk_dir <- paste0("inputs/",folder,"/")
celltypes <- c("B","CD4_T","CD8_T","CD14_monocytes","CD16_monocytes","NK")

## outputs
residuals_dir <- paste0("outputs/",folder,"/")

## read in meta data from individuals
md <- read.table(paste0("inputs/",folder,"/_MIS-C_meta_data_FULL.csv"), header = TRUE, sep = ",")
md$sample_ID <- factor(md$sample_ID)
md$experiment_batch <- factor(md$experiment_batch)
md$individual <- factor(md$individual)
md$dataset <- factor(md$dataset, levels = c("MIS-C","Zhang"))
md$cohort <- factor(md$cohort, levels = c("Genentech","Yale","PRISM","DBCS","Zhang"))
md$phase <- factor(md$phase, levels = c("control","acute","follow"))
md$timepoint <- factor(md$timepoint, levels = c("control","acute","FU-1mo","FU-2mo","FU-3mo","FU-6mo","FU-9mo","FU-12mo","FU-18mo"))
md$sex <- factor(md$sex, levels = c("male","female"))
md$tp_collapse <- factor(md$tp_collapse, levels = c("control","acute","T1","T2"))
rownames(md) <- md$sample_ID
md$Age_scale <- scale(md$age_numeric)

for (i in 1:length(celltypes)){

	cell_type_i <- celltypes[i]
	meta_data_i <- md
	reorder_names <- rownames(meta_data_i)

	## read in pseudobulk
	reads <- readRDS(paste0(pseudobulk_dir,cell_type_i,"_pseudobulk.rds"))

	if(length(reorder_names) == dim(reads)[2]){
		reads <- reads[reorder_names]
	}else{
		correct_names <- colnames(reads)
		meta_data_i <- meta_data_i[rownames(meta_data_i) %in% correct_names,]
		reorder_names <- rownames(meta_data_i)
		reads <- reads[reorder_names]
	}
	length(which(colnames(reads)!=rownames(meta_data_i)))

	## subset correct meta_data counts
	counts <- subset(meta_data_i, select = c(paste0(cell_type_i)))
	colnames(counts)[1] <- "counts"
	meta_data_i <- cbind(meta_data_i, counts)

	## refactor
	meta_data_i$experiment_batch <- factor(meta_data_i$experiment_batch)
	meta_data_i$dataset <- factor(meta_data_i$dataset, levels = c("MIS-C","Zhang"))
	meta_data_i$sex <- factor(meta_data_i$sex, levels = c("male","female"))

	## remove lowly-expressed genes
	dge <- DGEList(counts = reads)
	dge <- calcNormFactors(dge)
	design = model.matrix(~ 0 + dataset, data = meta_data_i)
	## remove columns that are all 0s
	design <- design[, colSums(design != 0) > 0]

	v <- voom(dge, design, plot = TRUE)

	## median logCPM filtering
	if(cell_type_i == "CD16_monocytes"){
		tab = data.frame(genes = rownames(reads), medians=apply(v$E, 1, median), order = 1:nrow(reads))
		tab = tab[order(-tab$medians), ]
		tab$order_by_median = 1:nrow(tab)
		tab = tab[order(tab$order), ]
		reads <- reads[which(tab$medians > 3.5), ]
	}else if(cell_type_i == "CD14_monocytes" || cell_type_i == "PBMC" || cell_type_i == "CD4_T"){
		tab = data.frame(genes = rownames(reads), medians=apply(v$E, 1, median), order = 1:nrow(reads))
		tab = tab[order(-tab$medians), ]
		tab$order_by_median = 1:nrow(tab)
		tab = tab[order(tab$order), ]
		reads <- reads[which(tab$medians > 1.5), ]
	}else if(cell_type_i == "B" || cell_type_i == "CD8_T"){
		tab = data.frame(genes = rownames(reads), medians=apply(v$E, 1, median), order = 1:nrow(reads))
		tab = tab[order(-tab$medians), ]
		tab$order_by_median = 1:nrow(tab)
		tab = tab[order(tab$order), ]
		reads <- reads[which(tab$medians > 2.5), ]
	}else if(cell_type_i == "NK"){
		tab = data.frame(genes = rownames(reads), medians=apply(v$E, 1, median), order = 1:nrow(reads))
		tab = tab[order(-tab$medians), ]
		tab$order_by_median = 1:nrow(tab)
		tab = tab[order(tab$order), ]
		reads <- reads[which(tab$medians > 4), ]
	}

	## voom after removal of lowly expressed genes
	dge <- DGEList(counts = reads)
	dge <- calcNormFactors(dge)
	design <- model.matrix(~ 0 + dataset, data = meta_data_i)
	v <- voom(dge, design, plot = TRUE)
	fit <-lmFit(v, design)
	fit <- eBayes(fit)

	## get residuals (intercept == 0 right now) to regress out capture effect
	residuals <- residuals.MArrayLM(object = fit, v)
	length(which(colnames(residuals)!=rownames(meta_data_i)))

	## get average capture effect
	avg_effect <- rowMeans(fit$coefficients)

	## add average capture effect back into residuals 
	corrected_expression <- apply(residuals,2,function(x){x + avg_effect}) 
	weights <- v$weights
	colnames(weights) <- colnames(corrected_expression)
	rownames(weights) <- rownames(corrected_expression)
	
	## write expression 
	write.table(corrected_expression, paste0(residuals_dir,cell_type_i,"_expression_DatasetResid_ModelExpBatch.txt"), quote = FALSE, sep = ",")

	## write weights
	write.table(weights, paste0(residuals_dir,cell_type_i,"_weights_DatasetResid_ModelExpBatch.txt"), quote = FALSE, sep = ",")
  	print(paste0(cell_type_i, ": ", nrow(dge), " genes"))

	## correct for covariates to get GE matrix for PCA, plotting
	design2 <- model.matrix(~ sex + Age_scale + experiment_batch + counts, data = meta_data_i)
	vfit <- lmFit(corrected_expression, weights = weights, design2)
	vfit <- eBayes(vfit)

	residuals2 <- residuals.MArrayLM(object = vfit, corrected_expression)
	intercept <- vfit$coefficients[,1]
	corrected_expression2 <- apply(residuals2, 2, function(x){x + intercept}) 

	write.table(corrected_expression2, paste0(residuals_dir,cell_type_i,"_expression_corrected_DatasetResid_ModelExpBatch_Age_Sex_Counts.txt"), quote = FALSE, sep = ",")
}


