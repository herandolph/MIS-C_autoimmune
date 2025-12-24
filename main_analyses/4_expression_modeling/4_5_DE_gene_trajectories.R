library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)
library(wrapr)
library(ggpubr)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(dendextend)
library(cowplot)
library(colorspace)

current = getwd()
folder = "4_expression_modeling"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

## directories
celltypes <- "CD14_monocytes"
out_dir <- paste0("outputs/",folder,"/")
residuals_dir <- paste0("inputs/",folder,"/")

## read in meta data from individuals
md <- read.table(paste0("inputs/",folder,"/_MIS-C_meta_data_FULL.csv"), header = TRUE, sep = ",")

## subset on MIS-C patients
md <- subset(md, tp_collapse %in% c("control","acute","T1","T2"))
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

md <- subset(md, tp_collapse %in% c("acute","T1","T2"))

## read in results
for(j in 1:length(celltypes)){

	cell_type_i <- celltypes[j]
	cols <- c("#008b67","#0083bd","#7570b3")

	res <- read.table(paste0("inputs/",folder,"/CD14_monocytes_quant_results_with_qvalues.txt"), header = TRUE, sep = ",", check.names = FALSE)
	hits <- subset(res, qvalue_quant < 0.1 & betas_quant < -0.5)$genes 

	exp <- read.table(paste0(residuals_dir,cell_type_i,"_expression_corrected_DatasetResid_ModelExpBatch_Age_Sex_Counts.txt"), header = TRUE, sep = ",", check.names = FALSE)
	exp <- exp[, colnames(exp) %in% rownames(md)]

	## normalize data
	exp$genes <- rownames(exp)
	exp <- subset(exp, genes %in% hits); exp$genes <- NULL
	exp_t <- as.data.frame(t(exp))

	dat <- t(exp_t)
	tab = dat

	## quantile normalize such that each gene is scaled to mean 0, variance 1 across samples
	norm_ttab <- matrix(, nrow = nrow(tab), ncol = ncol(tab))
	for (z in 1:nrow(tab)){
		exp <- tab[z,]
		exp_QN <- qqnorm(exp, plot = FALSE)
		exp_QN <- exp_QN$x
		norm_ttab[z,] <- exp_QN
	}

	rownames(norm_ttab) <- rownames(tab)
	colnames(norm_ttab) <- colnames(tab)

	tab_norm = data.frame(norm_ttab)
	colnames(tab_norm) <- gsub("\\.","-",colnames(tab_norm))
	rownames(tab_norm) = rownames(tab)

	## dendrogram and clustering
	clusters <- hclust(dist(tab_norm))
	dend1 <- as.dendrogram(clusters)

	dend1 <- color_branches(dend1, k = 6)
	dend1 <- color_labels(dend1, k = 6)
	
	tab_norm$clusters_k = data.frame(cutree(dend1, k = 6))[ ,1]

	# more parameters of dendrogram
	ordered_tab <- tab_norm
	ordered_genes <- labels(dend1)

	ordered_tab = ordered_tab[ordered_genes, ]
	ordered_tab$ordered_genes = factor(rownames(ordered_tab), levels = rownames(ordered_tab))
	ordered_tab = ordered_tab[order(ordered_tab$ordered_genes), ]

	## obtain colors for each cluster for downstream plotting
	colors <- get_leaves_branches_col(dend1)
	clusters <- ordered_tab$clusters_k
	colors_df <- as.data.frame(cbind(clusters, colors))
	colors_df <- distinct(colors_df)

    ## mean expression plots per cluster
	values = unique(ordered_tab$clusters_k)
	values = values[order(values)]
	ordered_tab$cluster_def = 0

	for(i in 1:length(values))
	{
	    set = which(ordered_tab$clusters_k == values[i])
	    ordered_tab$cluster_def[set] = i
	}

	## go through clusters to plot
	clusters_as_they_appear = unique(ordered_tab$cluster_def)
	types <- list()

	for(i in 1:length(clusters_as_they_appear)){

		cluster_i <- clusters_as_they_appear[i]
		types[[i]] <- as.character(subset(ordered_tab, cluster_def %in% cluster_i)$ordered_genes)
	}

	names(types) <- paste0("cluster_",clusters_as_they_appear)

	## collapse clusters given their trajectories
	types_NEW <- list()
	types_NEW[[1]] <- c(types[["cluster_4"]], types[["cluster_2"]])
	types_NEW[[2]] <- c(types[["cluster_1"]], types[["cluster_3"]])
	types_NEW[[3]] <- c(types[["cluster_5"]])
	names(types_NEW) <- c("cluster_1","cluster_2","cluster_3")

	plot_template = data.frame(tp_collapse = c("acute","early_FU","late_FU"), time = c(0,1,2))
	plot_template$tp_collapse = factor(plot_template$tp_collapse, levels = unique(plot_template$tp_collapse))

	## plot trajectory for all clusters
	plots_list <- list()
	timepoints <- c("acute","T1","T2")

	for(i in 1:length(types_NEW)){

		type_i <- as.character(unlist(types_NEW[i]))
		name_i <- names(types_NEW)[i]
		col_i <- cols[i]

		out <- plot_template
	    chunk <- tab_norm[rownames(tab_norm) %in% type_i, ]
	    title = paste0(gsub("_"," ",name_i),", n = ",nrow(chunk))

	    for(z in 1:length(timepoints)){
	    	timepoint_j <- timepoints[z]
	    	samples_j <- as.character(subset(md, tp_collapse %in% timepoint_j)$sample_ID)
	    	chunk_j <- chunk[, colnames(chunk) %in% samples_j]

	    	## for each cytokine, average across controls
	    	chunk_jAvg <- as.data.frame(rowMeans(chunk_j))

	    	## then average across cytokines/calculate other metrics
	    	mean_j = as.vector(apply(chunk_jAvg, 2, mean))
		    sd_j = as.vector(apply(chunk_jAvg, 2, sd))
		    sem_j = as.vector(apply(chunk_jAvg, 2, sd)/sqrt(nrow(chunk_jAvg)))
		    CI_low_j = as.vector(apply(chunk_jAvg, 2, function(x){quantile(x,0.025)}))
		    CI_high_j = as.vector(apply(chunk_jAvg, 2, function(x){quantile(x,0.975)}))

		    if(z == 1){
		    	out_j <- cbind(mean_j, sd_j, sem_j, CI_low_j, CI_high_j)
		    }else{
		    	out_jj <- cbind(mean_j, sd_j, sem_j, CI_low_j, CI_high_j)
		    	out_j <- rbind(out_j, out_jj)
		    }
	    }

	    colnames(out_j) <- c("mean","sd","sem","CI_low","CI_high")
	    out <- cbind(out, out_j)
	    out$type <- name_i

		if(i == 1){
			out_all <- out
		}else{
			out_all <- rbind(out_all, out)
		}
	}

	out_all$type <- gsub("_"," ", out_all$type)
	out_all$type <- factor(out_all$type, levels = c("cluster 1","cluster 2","cluster 3"))
	col_order <- c("gray90","gray90","#655faa")
	plot <- ggplot(out_all) + 
			geom_point(aes(x = time, y = mean, color = type, fill = type), show.legend = F, size = 2) + 
			geom_line(aes(x = time, y = mean, color = type)) + 
			geom_ribbon(aes(x = time, ymin = mean - sd,ymax = mean + sd, color = type, fill = type), alpha = 0.5, colour = NA) + 
			geom_line(data = subset(out_all, type %in% c("cluster 3")), aes(x = time, y = mean), color = "#655faa") + 
			geom_point(data = subset(out_all, type %in% c("cluster 3")), aes(x = time, y = mean, fill = type), show.legend = F, size = 2, color = "#655faa") +
			theme_bw() + 
			xlab("") + 
			ylab("mean, QN GE") +
			theme(legend.position="right",
					axis.text.y   = element_text(size=14),
					axis.text.x   = element_text(size=14),
					axis.title.y  = element_text(size=14),
					axis.title.x  = element_text(size=14),
					panel.background = element_blank(),
					panel.grid.major = element_blank(),
					panel.grid.minor = element_blank(),
					# axis.line = element_line(colour = "black"),
					panel.border = element_rect(colour = "black", fill=NA, size=0.75,linetype="solid"),
					legend.title=element_blank(),
					legend.text=element_text(size=12),
					legend.key.size = unit(1, 'lines')
			) + 
			scale_fill_manual(values = col_order) +
			scale_color_manual(values = col_order) +
			scale_x_continuous(labels = c("acute","early FU","late FU"), breaks = c(0,1,2)) +
			ggtitle("effect size < -0.5, qval < 0.1")

	pdf(paste0(out_dir,"DE_cluster_trajectories.pdf"), height = 3.42, width = 4.75, useDingbats = FALSE)
	print(plot)
	dev.off()
}

