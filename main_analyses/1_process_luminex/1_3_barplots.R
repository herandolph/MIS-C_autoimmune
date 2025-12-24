library(tidyverse)
library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(gridExtra)
library(data.table)
library(mgsub)
library(ggplot2)
library(ggrepel)
library(ggfortify)
library(ggpubr)
library(egg)
library(ggbeeswarm)

current = getwd()
folder = "1_process_luminex"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

## read in data
dat <- read.csv(paste0("inputs/",folder,"/luminex_data.csv"))
rownames(dat) <- dat$sample_ID
md <- read.csv(paste0("inputs/",folder,"/luminex_meta_data.csv"))
rownames(md) <- md$sample_ID

cyt_remove <- c("IL17EIL25","IL17F","IL18","IL22","IL27","MCSF","MDC","MIGCXCL9","PDGFAA","PDGFABBB","IL3")

## remove outlier
outlier <- c("DBCS-70-01_control")
md <- md[!rownames(md) %in% outlier, ]

## create sample lists
sample_list <- md$sample_ID

## filter samples
md_plot <- subset(md, sample_ID %in% sample_list)

## select cytokine columns 
dat <- dat[, c(1, 3:ncol(dat))]
dat <- dat[, !colnames(dat) %in% cyt_remove]

# set NA values to 0 and join
dat[is.na(dat)] <- 0
dat <- dat[rownames(dat) %in% rownames(md_plot), ]
dat_i <- join(dat, md_plot, by = "sample_ID")

## get time info
dat_i$timepoint <- factor(dat_i$timepoint, levels = c("control", "acute", "FU-1mo", "FU-3mo", "FU-6mo", "FU-9mo", "FU-12mo", "FU-18mo"))
dat_i$tp_collapse <- dat_i$timepoint
dat_i$tp_collapse <- revalue(dat_i$tp_collapse, c("FU-1mo" = "T1", "FU-3mo" = "T1", "FU-6mo" = "T2", "FU-9mo" = "T2", "FU-12mo" = "T2", "FU-18mo" = "T2"))
dat_i$tp_collapse <- factor(dat_i$tp_collapse, levels = c("control", "acute", "T1", "T2"))

## for each cytokine, plot the distribution by timepoint
cytokines <- c("IL13","IL6")

for(i in 1:length(cytokines)){

	cytokine_i <- cytokines[i]
	dat_ii <- subset(dat_i, select = c("sample_ID","tp_collapse",paste0(cytokine_i)))
	colnames(dat_ii)[3] <- "cyt"

	## calc avg by group
	avg <- as.data.frame(dat_ii %>% group_by(tp_collapse) %>% summarise_at(vars(cyt), funs(mean(., na.rm=TRUE))))
	colnames(avg)[2] <- "avg"
	dat_ii <- join(dat_ii, avg, by = "tp_collapse")

	my_comparisons <- list( c("control", "acute"), c("control", "T1"), c("control","T2"))

	plot <- ggplot(dat_ii, aes(tp_collapse, cyt)) +
					geom_col(data = avg, aes(x = tp_collapse, y = avg, color = tp_collapse, fill = tp_collapse), width = 0.65, alpha = 0.45, size = 0.75) +
					geom_beeswarm(aes(fill = tp_collapse, color = tp_collapse), size = 1.9, shape = 21, cex = 3, alpha = 0.6) +
					scale_fill_manual(values = c("grey35","#fe2c7a","#009093","#531b92")) +
					scale_color_manual(values = c("grey35","#fe2c7a","#009093","#531b92")) +
					theme_classic() +
					theme(panel.grid.major = element_blank(), 
						  panel.grid.minor = element_blank(),
						  legend.position = "none",
						  legend.title=element_blank(),
						  title = element_text(size = 7),
						  axis.text.y = element_text(size = 11.7),
						  axis.text.x = element_text(size = 11.3),
						  axis.title.x = element_text(size = 11.7),
						  axis.title.y = element_text(size = 11.7),
						  panel.spacing = unit(2, "lines")) +
					stat_compare_means(comparisons = my_comparisons, size = 3.4, method = "wilcox.test", bracket.size = 0.4) +
					ggtitle(paste0(cytokine_i)) +
					scale_x_discrete(labels = c("ctl","acute","early\nFU","late\nFU")) +
					xlab("") +
					ylab(paste0("concentration (pg/ml)")) +
					scale_y_continuous(expand = expansion(mult = c(0, 0.1))) 
		pdf(paste0("outputs/",folder,"/barplot_",cytokine_i,".pdf"), height = 3, width = 2.3)
		print(plot)
		dev.off()
}


