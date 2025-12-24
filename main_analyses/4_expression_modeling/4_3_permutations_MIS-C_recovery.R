library(limma)
library(edgeR)
library(ggplot2)
library(cowplot)
library(reticulate)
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

celltypes <- c("B","CD4_T","CD8_T","NK","CD14_monocytes","CD16_monocytes")
residuals_dir <- paste0("inputs/",folder,"/")
permutations_dir <- paste0("outputs/",folder,"/")

## read meta data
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

## subset out controls
md <- subset(md, !tp_collapse %in% "control")

num_permutations <- c(1:10)
set.seed(2025)

for (j in 1:length(celltypes)){

		cell_type_i <- celltypes[j]
		meta_data_i <- md
		reorder_names <- rownames(meta_data_i)

		## read in corrected expression
		residuals <- read.table(paste0(residuals_dir,cell_type_i,"_expression_DatasetResid_ModelExpBatch.txt"), header = TRUE, sep = ",", check.names = FALSE)
		residuals <- residuals[colnames(residuals) %in% meta_data_i$sample_ID]

		## read in weights
		weights <- read.table(paste0(residuals_dir,cell_type_i,"_weights_DatasetResid_ModelExpBatch.txt"), header = TRUE, sep = ",", check.names = FALSE)
		weights <- weights[colnames(weights) %in% meta_data_i$sample_ID]

		if(length(reorder_names) == dim(residuals)[2]){
			residuals <- residuals[reorder_names]
			weights <- weights[reorder_names]
		}else{
			correct_names <- colnames(residuals)
			meta_data_i <- meta_data_i[rownames(meta_data_i) %in% correct_names,]
			weights <- weights[,colnames(weights) %in% correct_names]
			reorder_names <- rownames(meta_data_i)
			residuals <- residuals[reorder_names]
			weights <- weights[reorder_names]
		}

		length(which(colnames(residuals)!=rownames(meta_data_i)))

		## subset correct meta_data counts
		counts <- subset(meta_data_i, select = c(paste0(cell_type_i)))
		colnames(counts)[1] <- "counts"
		meta_data_i <- cbind(meta_data_i, counts)

		## refactor
		meta_data_i$experiment_batch <- factor(meta_data_i$experiment_batch)
		meta_data_i$tp_collapse <- factor(meta_data_i$tp_collapse)
		meta_data_i$dataset <- factor(meta_data_i$dataset, levels = c("MIS-C","Zhang"))
		meta_data_i$sex <- factor(meta_data_i$sex, levels = c("male","female"))

		## model quantitative tp collapse
		meta_data_i$quant <- meta_data_i$tp_collapse
		meta_data_i$quant <- revalue(meta_data_i$quant, c("acute" = "0", "T1" = "1", "T2" = "2"))
		meta_data_i$quant <- as.numeric(as.character(meta_data_i$quant))

		for (i in 1:length(num_permutations)){

			perm_number <- num_permutations[i]

			## PERMUTE TIME ACROSS INDIVIDUALS
			meta_data_PERM <- meta_data_i
			meta_data_PERM$perm <- sample(meta_data_PERM$quant)

			reorder_names <- rownames(meta_data_PERM)
			residuals <- residuals[reorder_names]
			weights <- weights[reorder_names]

			length(which(colnames(residuals)!=rownames(meta_data_PERM)))
			length(which(colnames(weights)!=rownames(meta_data_PERM)))
			length(which(colnames(residuals)!=colnames(weights)))

			## differential expression
			design = model.matrix(~ sex + Age_scale + experiment_batch + counts + perm, data = meta_data_PERM)
			## remove columns that are all 0s
			design <- design[, colSums(design != 0) > 0]

			vfit <- lmFit(residuals, weights = weights, design)
			vfit <- eBayes(vfit)

			pvalues = as.data.frame(vfit$p.value[, which(colnames(vfit$coefficients) %in% c(paste0("perm")))]); colnames(pvalues)[1] <- paste0("pvalues_quant-perm_",perm_number,"_",cell_type_i)
			pvalues$genes <- rownames(pvalues)

			if(i == 1){
				results <- pvalues
			}else{
				results <- merge(results, pvalues, by = "genes")
			}

			write.table(results, paste0(permutations_dir,"permutations_",cell_type_i,"_recovery.txt"), quote = FALSE, sep = ",", row.names = FALSE)
		}
		print(cell_type_i)
}
