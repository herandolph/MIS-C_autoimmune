library(ggplot2)
library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(gridExtra)
library(data.table)
library(ggfortify)
library(ggrepel)
library(egg)

current = getwd()
folder = "4_expression_modeling"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

working_dir <- paste0("inputs/",folder,"/")

## read in meta data
md <- read.table(paste0("inputs/",folder,"/_MIS-C_meta_data_FULL.csv"), header = TRUE, sep = ",")
md$sample_ID <- factor(md$sample_ID)
md$experiment_batch <- factor(md$experiment_batch)
md$individual <- factor(md$individual)
md$dataset <- factor(md$dataset, levels = c("MIS-C","IAV","IFN_memory","Zhang"))
md$cohort <- factor(md$cohort, levels = c("Genentech","Yale","PRISM","DBCS","IAV","IFN_memory","Zhang"))
md$phase <- factor(md$phase, levels = c("control","acute","follow"))
md$timepoint <- factor(md$timepoint, levels = c("control","acute","FU-1mo","FU-2mo","FU-3mo","FU-6mo","FU-9mo","FU-12mo","FU-18mo"))
md$sex <- factor(md$sex, levels = c("male","female"))
md$tp_collapse <- factor(md$tp_collapse, levels = c("control","acute","T1","T2"))
rownames(md) <- md$sample_ID
md$Age_scale <- scale(md$age_numeric)

celltypes <- c("CD14_monocytes","CD4_T")
types <- c("DatasetResid_ModelExpBatch")

for(j in 1:length(types)){

	type_j <- types[j]
	results_dir <- paste0("outputs/",folder,"/")

	plots_list3 <- list()

	for (i in 1:length(celltypes)){

		celltype_i <- celltypes[i]
		meta_data_i <- md
		reorder_names <- rownames(meta_data_i)

		GE <- read.table(paste0(working_dir,celltype_i,"_expression_corrected_",type_j,"_Age_Sex_Counts.txt"), header = TRUE, sep = ",", check.names = FALSE)
		
		## match meta data order
		if(length(reorder_names) == dim(GE)[2]){
			GE <- GE[reorder_names]
		}else{
			correct_names <- colnames(GE)
			meta_data_i <- meta_data_i[rownames(meta_data_i) %in% correct_names,]
			reorder_names <- rownames(meta_data_i)
			GE <- GE[reorder_names]
		}

		length(which(colnames(GE)!=rownames(meta_data_i)))

		sampleTable.order = meta_data_i
		voomed_reads.order = GE

		pca = prcomp(t(voomed_reads.order))

		plots_list3[[i]] <- autoplot(pca, data = sampleTable.order, fill = 'phase', color = "black", size = 2.5, shape = 21) + stat_ellipse(aes(color = phase, fill = phase), level = 0.8, geom = "polygon", alpha = 0.1) + theme_bw() + 
		theme(panel.grid.major = element_blank(), 
							  panel.grid.minor = element_blank(), 
							  legend.position = "right", 
							  legend.title = element_blank(), 
							  panel.border = element_rect(colour = "black", fill = NA, size = 0.75),
							  legend.text = element_text(size = 13), 
							  axis.title.x = element_text(size = 13),
				  			  axis.title.y = element_text(size = 13),
				  			  axis.text.x = element_text(size = 13),
				  			  axis.text.y = element_text(size = 13)) + 
		scale_fill_manual(values = c("grey65","#fe2c7a","#009093"), labels = c("control", "acute", "follow-up")) + scale_color_manual(values = c("grey65","#fe2c7a","#009093")) + ggtitle(paste0(celltype_i))

		print(celltype_i)
	}

	pdf(paste0(results_dir,"PCA_phase.pdf"), height = 3.5, width = 9.75)
	grid.arrange(grobs = plots_list3, ncol = 2)
	dev.off()
}

