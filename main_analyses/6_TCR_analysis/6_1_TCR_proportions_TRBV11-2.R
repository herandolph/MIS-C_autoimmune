library(tidyverse)
library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(gridExtra)
library(data.table)
library(mgsub)
library(ggplot2)
library(ggpubr)
library(egg)
library(Seurat)
library(grid)
library(ggbeeswarm)

current = getwd()
folder = "6_TCR_analysis"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

out_dir <- paste0("outputs/",folder,"/")

## read in 
dat_all <- readRDS("inputs/3_process_scTCR/MIS-C_Zhang_Hao_et_al_TCR_CLEANED.rds")
dat <- dat_all@meta.data
outlier <- c("BT-MISC-06_acute","Zhang-1046_acute","Zhang-1061_acute")
dat <- subset(dat, !sample_ID %in% outlier)

TCRs <- list("TRA;TRB_ALL" = c("TRA;TRB"))
dat <- subset(dat, chain %in% TCRs)

# TCRs that are shared in > 80% of the samples
shared_TCRs <- read.table(paste0("inputs/",folder,"/shared-intersect_TCRs_RELAXED.txt"), header = FALSE)$V1

## get meta data
dat$V.name <- gsub("/","_",dat$V.name)
dat <- subset(dat, V.name %in% shared_TCRs)

## break the V genes up
df_collapse <- subset(dat, select = c(sample_ID, V.name))
df_collapse <- separate(df_collapse, V.name, sep = ";", into = c("V1","V2"))
df_collapse$cell_ID <- rownames(df_collapse)

## convert to long so that T cells with multiple receptors will collapse to one column
df_collapse <- reshape2::melt(df_collapse, id.vars = c("cell_ID","sample_ID"))
df_collapse$variable <- NULL; names(df_collapse)[3] <- "V_name"
table(TCRs %in% df_collapse$V_name)

## rename and combine cell types
dat$T_cell_grouped <- "other"
dat$T_cell_grouped <- ifelse(dat$predicted.celltype.l2 %in% c("CD4 TCM","CD4 Naive","CD4 TEM","Treg"), "CD4 T", dat$T_cell_grouped)
dat$T_cell_grouped <- ifelse(dat$predicted.celltype.l2 %in% c("CD8 Naive","CD8 TCM","CD8 TEM"), "CD8 T", dat$T_cell_grouped)
dat$T_cell_grouped <- ifelse(dat$predicted.celltype.l2 %in% c("MAIT"), "MAIT", dat$T_cell_grouped)
table(factor(dat$T_cell_grouped))

celltypes <- "CD8 T"
#celltypes <- "CD8 TEM"
TCRs <- "TRBV11-2"

for(i in 1:length(celltypes)){

	celltype_i <- celltypes[i]
	plots <- list()

	dat_m <- dat
	dat_m <- subset(dat_m, T_cell_grouped %in% celltype_i)

	## break the V genes up
	df_collapse <- subset(dat_m, select = c(sample_ID, V.name))
	df_collapse <- separate(df_collapse, V.name, sep = ";", into = c("V1","V2"))
	df_collapse$cell_ID <- rownames(df_collapse)

	## convert to long so that T cells with multiple receptors will collapse to one column
	df_collapse <- reshape2::melt(df_collapse, id.vars = c("cell_ID","sample_ID"))
	df_collapse$variable <- NULL; names(df_collapse)[3] <- "V_name"
	table(TCRs %in% df_collapse$V_name)

	for(j in 1:length(TCRs)){

		TCR_j <- TCRs[j]
		samples <- unique(df_collapse$sample_ID)
		T_props_OUT <- c()

		## within each sample, calculate the proportion of T cells that are positive for that T cell population
		for(z in 1:length(samples)){
			sample_z <- samples[z]

			dat_s <- subset(df_collapse, sample_ID %in% sample_z)
			T_cells <- nrow(subset(dat_s, V_name %in% TCR_j))
			total_cells <- nrow(dat_s)/2
			T_cell_prop <- (T_cells/total_cells) * 100

			if(z == 1){
				T_props_OUT <- c(sample_z, T_cell_prop)
			}else{
				out_z <- c(sample_z, T_cell_prop)
				T_props_OUT <- rbind(T_props_OUT, out_z)
			}
		}

		T_props_OUT <- as.data.frame(T_props_OUT)
		colnames(T_props_OUT) <- c("sample_ID","proportion")
		T_props_OUT$proportion <- as.numeric(as.character(T_props_OUT$proportion))

		meta_data_z <- subset(dat_m, select = c(sample_ID, tp_collapse, phase))
		meta_data_z <- meta_data_z[!duplicated(meta_data_z$sample_ID), ]
		T_props_OUT <- join(T_props_OUT, meta_data_z, by = "sample_ID")
		T_props_OUT$tp_collapse <- factor(T_props_OUT$tp_collapse, levels = c("control","acute","T1","T2"))

		## calc average
		avg <- as.data.frame(T_props_OUT %>% group_by(tp_collapse) %>% summarise_at(vars(-phase, -sample_ID), funs(mean(., na.rm=TRUE))))
		colnames(avg)[2] <- "avg"
		T_props_OUT <- join(T_props_OUT, avg, by = "tp_collapse")

		my_comparisons <- list( c("control", "acute"), c("acute","T2"), c("control", "T2"))

		T_props_OUT <- subset(T_props_OUT, !tp_collapse %in% c("T1"))
		avg <- subset(avg, !tp_collapse %in% c("T1"))

		plots <- ggplot(T_props_OUT, aes(tp_collapse, proportion)) +
					geom_col(data = avg, aes(x = tp_collapse, y = avg, fill = tp_collapse, color = tp_collapse), alpha = 0.15, width = 0.6, size = 0.45) +
					geom_quasirandom(aes(fill = tp_collapse, color = tp_collapse), size = 2, alpha = 0.8, width = 0.1, shape = 21, height = 0) +
					scale_fill_manual(values = c("grey55","#fe2c7a","#531b92")) +
					scale_color_manual(values = c("grey55","#fe2c7a","#531b92")) +
					scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
					theme_classic() +
					theme(panel.grid.major = element_blank(), 
						  panel.grid.minor = element_blank(),
						  legend.position = "none",
						  legend.title=element_blank(),
						  title = element_text(size = 8.5),
						  axis.text.y = element_text(size = 10.5),
						  axis.text.x = element_text(size = 10.5, angle = 45, vjust = 1, hjust=1),
						  axis.title.x = element_text(size = 10.5),
						  axis.title.y = element_text(size = 10.5),
						  panel.spacing = unit(2, "lines"),
						  axis.line = element_line(colour = 'black', size = 0.3)) +
					stat_compare_means(comparisons = my_comparisons, size = 3.4, method = "wilcox.test") +
					scale_x_discrete(labels = c("control","acute","late\nFU")) +
					xlab("") +
					ylab(paste0("% TRBV11-2+\n",paste0(celltypes)," cells"))
		pdf(paste0(out_dir,"TRBV11-2_",celltype_i,".pdf"), height = 2.65, width = 2.3)
		print(plots)
		dev.off()
	}
	print(celltype_i)
}



