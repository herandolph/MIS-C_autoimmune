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

celltypes <- c("B")
residuals_dir <- paste0("inputs/",folder,"/")
permutations_dir <- paste0("inputs/",folder,"/permutations_sex/")

## outputs
results_dir <- paste0("outputs/",folder,"/")

## read meta data
md <- read.table(paste0("inputs/",folder,"/_MIS-C_meta_data_FULL.csv"), header = TRUE, sep = ",")
## subset only patients
md <- subset(md, phase %in% c("acute","follow")) 
## factor
md$sample_ID <- factor(md$sample_ID)
md$experiment_batch <- factor(md$experiment_batch)
md$individual <- factor(md$individual)
md$dataset <- factor(md$dataset, levels = c("MIS-C","Zhang"))
md$cohort <- factor(md$cohort, levels = c("Genentech","Yale","PRISM","Zhang"))
md$phase <- factor(md$phase, levels = c("acute","follow"))
md$timepoint <- factor(md$timepoint, levels = c("acute","FU-1mo","FU-2mo","FU-3mo","FU-6mo","FU-9mo","FU-12mo","FU-18mo"))
md$sex <- factor(md$sex, levels = c("female","male"))
md$tp_collapse <- factor(md$tp_collapse, levels = c("acute","T1","T2"))
rownames(md) <- md$sample_ID
md$Age_scale <- scale(md$age_numeric)

for (i in 1:length(celltypes)){

		cell_type_i <- celltypes[i]
		meta_data_i <- md
		reorder_names <- rownames(meta_data_i)

		# read in permutations
		permutations <- read.table(paste0(permutations_dir,"permutations_",cell_type_i,"_sex.txt"), header = TRUE, sep = ",", check.names = FALSE)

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

		meta_data_i$experiment_batch <- factor(meta_data_i$experiment_batch)
		meta_data_i$dataset <- factor(meta_data_i$dataset, levels = c("MIS-C","Zhang"))
		meta_data_i$sex <- factor(meta_data_i$sex, levels = c("male","female"))

		## model quantitative time
		meta_data_i$quant <- meta_data_i$tp_collapse
		meta_data_i$quant <- revalue(meta_data_i$quant, c("acute" = "0", "T1" = "1", "T2" = "2"))
		meta_data_i$quant <- as.numeric(as.character(meta_data_i$quant))

		## add counts
		counts <- subset(meta_data_i, select = c(paste0(cell_type_i)))
		colnames(counts)[1] <- "counts"
		meta_data_i <- cbind(meta_data_i, counts)

		design = model.matrix(~ Age_scale + experiment_batch + counts + sex + quant:sex, data = meta_data_i)
		design <- design[, colSums(design != 0) > 0]

		vfit <- lmFit(residuals, weights = weights, design)
		vfit <- eBayes(vfit)

		contrast <- c(10,11)
		vec=rep(0,length(colnames(design)))
	    vec[abs(contrast)]=contrast/abs(contrast)
	    fit2 <- contrasts.fit(vfit, vec)
	    fit2 <- eBayes(fit2)

		## collect outputs
		betas = as.data.frame(vfit$coefficients[, which(colnames(vfit$coefficients) %in% c("sexfemale"))]); colnames(betas)[1] <- paste0("betas_sex")
		t_stats_Reg = as.data.frame(cbind(rownames(topTable(vfit, coef = "sexfemale", number = Inf)), topTable(vfit, coef = "sexfemale", number = Inf)$t))
		t_stats_Reg$V2 <- as.numeric(as.character(t_stats_Reg$V2))
		colnames(t_stats_Reg) <- c("genes",paste0("t_stat_sexOnly"))

		betas_Intrxn = as.data.frame(fit2$coefficients); colnames(betas_Intrxn)[1] <- paste0("betas_sexIntrxn")
		p_values = as.data.frame(fit2$p.value); colnames(p_values)[1] <- paste0("pvalues_sex")
		fdrs = as.data.frame(p.adjust(p_values[,1], method = "BH")); colnames(fdrs)[1] <- paste0("fdrs_sex")
		t_stats = as.data.frame(cbind(rownames(topTable(fit2, number = Inf)), topTable(fit2, number = Inf)$t))
		t_stats$V2 <- as.numeric(as.character(t_stats$V2))
		colnames(t_stats) <- c("genes",paste0("t_stat_sexIntrxn"))

		results <- cbind(betas, betas_Intrxn, p_values, fdrs)
		results$genes <- rownames(results)
		results <- join(results, t_stats_Reg, by = "genes")
		results <- join(results, t_stats, by = "genes")

		## match row names for permutations
		perms <- permutations[match(results$genes, permutations$genes),]
		length(which(results$genes!=perms$genes))
		rownames(results) <- results$genes; results$genes <- NULL
		rownames(perms) <- perms$genes; perms$genes <- NULL
	
		## calculate qvalues using a permutation-based null
		emp_pvalues <- empPvals(stat = -log10(results[,3]), stat0 = -log10(as.matrix(perms)), pool = T)
		qvalues <- qvalue(p = emp_pvalues)$qvalue
		results <- cbind(results, qvalues)
		colnames(results)[7] <- paste0("qvalue_sex")
		results$genes <- rownames(results)

		write.table(results, file = paste0(results_dir,cell_type_i,"_results_with_qvalues_Sex.txt"), quote = FALSE, sep = ",")

		numGenes <- dim(results)[1]
		numDEgenes_05_qval <- nrow(subset(results, qvalue_sex < 0.20 & abs(betas_sexIntrxn) > 0.5))
		numDEgenes_05_FDR <- nrow(subset(results, fdrs_sex < 0.05 & abs(betas_sexIntrxn) > 0.5))
		outs <- c(cell_type_i, "sex", numDEgenes_05_FDR, numDEgenes_05_qval, numGenes)

		if(i == 1){
			final_outs <- outs
		}else{
			final_outs <- rbind(final_outs, outs)
		}

	  	print(cell_type_i)
}

final_outs <- as.data.frame(final_outs)
final_outs


