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
library(qvalue)

current = getwd()
folder = "4_expression_modeling"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

celltypes <- c("B","CD4_T","CD8_T","NK","CD14_monocytes","CD16_monocytes")
residuals_dir <- paste0("inputs/",folder,"/")
permutations_dir <- paste0("inputs/",folder,"/permutations_recovery/")

## outputs
results_dir <- paste0("outputs/",folder,"/")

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

## subset out controls
md <- subset(md, !tp_collapse %in% "control")

for (i in 1:length(celltypes)){

		cell_type_i <- celltypes[i]
		meta_data_i <- md
		reorder_names <- rownames(meta_data_i)

		# read in permutations
		permutations <- read.table(paste0(permutations_dir,"permutations_",cell_type_i,"_recovery.txt"), header = TRUE, sep = ",", check.names = FALSE)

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
		length(which(colnames(weights)!=rownames(meta_data_i)))
		length(which(colnames(residuals)!=colnames(weights)))

		## refactor
		meta_data_i$experiment_batch <- factor(meta_data_i$experiment_batch)
		meta_data_i$tp_collapse <- factor(meta_data_i$tp_collapse)
		meta_data_i$dataset <- factor(meta_data_i$dataset, levels = c("MIS-C","Zhang"))
		meta_data_i$sex <- factor(meta_data_i$sex, levels = c("male","female"))

		## model quantitative tp collapse
		meta_data_i$quant <- meta_data_i$tp_collapse
		meta_data_i$quant <- revalue(meta_data_i$quant, c("acute" = "0", "T1" = "1", "T2" = "2"))
		meta_data_i$quant <- as.numeric(as.character(meta_data_i$quant))

		## model time differential expression
		if(cell_type_i == "PBMC"){
			design = model.matrix(~ sex + Age_scale + experiment_batch + CTC_PC1 + CTC_PC2 + quant, data = meta_data_i)
		}else{
			## add counts
			counts <- subset(meta_data_i, select = c(paste0(cell_type_i)))
			colnames(counts)[1] <- "counts"
			meta_data_i <- cbind(meta_data_i, counts)
			design = model.matrix(~ sex + Age_scale + experiment_batch + counts + quant, data = meta_data_i)
		}
		design <- design[, colSums(design != 0) > 0]

		vfit <- lmFit(residuals, weights = weights, design)
		vfit <- eBayes(vfit)

		## collect outputs
		betas = as.data.frame(vfit$coefficients[, which(colnames(vfit$coefficients) %in% c(paste0("quant")))]); colnames(betas)[1] <- paste0("betas_quant")
		p_values = as.data.frame(vfit$p.value[, which(colnames(vfit$coefficients) %in% c(paste0("quant")))]); colnames(p_values)[1] <- paste0("pvalues_quant")
		fdrs = as.data.frame(p.adjust(p_values[,1], method = "BH")); colnames(fdrs)[1] <- paste0("fdrs_quant")
		t_stats = as.data.frame(cbind(rownames(topTable(vfit, coef = paste0("quant"), number = Inf)), topTable(vfit, coef = paste0("quant"), number = Inf)$t))
		t_stats$V2 <- as.numeric(as.character(t_stats$V2))
		colnames(t_stats) <- c("genes",paste0("t_stat_quant"))

		results <- cbind(betas, p_values, fdrs)
		results$genes <- rownames(results)
		results <- join(results, t_stats, by = "genes")

		## match row names for permutations
		perms <- permutations[match(results$genes, permutations$genes),]
		length(which(results$genes!=perms$genes))
		rownames(results) <- results$genes; results$genes <- NULL
		rownames(perms) <- perms$genes; perms$genes <- NULL
	
		## calculate qvalues using a permutation-based null
		emp_pvalues <- empPvals(stat = -log10(results[,2]), stat0 = -log10(as.matrix(perms)), pool = T)
		qvalues <- qvalue(p = emp_pvalues)$qvalue
		results <- cbind(results, qvalues)
		colnames(results)[5] <- paste0("qvalue_quant")
		results$genes <- rownames(results)

		write.table(results, file = paste0(results_dir,cell_type_i,"_quant_results_with_qvalues_Recovery.txt"), quote = FALSE, sep = ",")

		numGenes <- dim(results)[1]
		numDEgenes_05_qval <- nrow(subset(results, qvalue_quant < 0.10 & abs(betas_quant) > 0.5))
		numDEgenes_05_FDR <- nrow(subset(results, fdrs_quant < 0.10 & abs(betas_quant) > 0.5))
		outs <- c(cell_type_i, "quant", numDEgenes_05_FDR, numDEgenes_05_qval, numGenes)

		if(i == 1){
			final_outs <- outs
		}else{
			final_outs <- rbind(final_outs, outs)
		}

	  	print(cell_type_i)
	}

colnames(final_outs) <- c("celltype","type","numDEgenes_fdr10_logFC0.5","numDEgenes_qval10_logFC0.5","num_genes_tested")
write.table(final_outs, file = paste0(results_dir,"DEG_numbers_Recovery.txt"), quote = FALSE, sep = "\t", row.names = FALSE)

