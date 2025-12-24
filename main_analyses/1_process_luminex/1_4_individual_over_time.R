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
dat_i$timepoint <- gsub("FU-","", dat_i$timepoint)
dat_i$timepoint <- factor(dat_i$timepoint, levels = c("control", "acute", "1mo", "3mo", "6mo", "9mo", "12mo", "18mo"))

## for each cytokine, plot the distribution by timepoint
cytokines <- c("IL13","IL6")
dup_tps <- c("BT-MISC-04","BT-MISC-05","BT-MISC-06","BT-MISC-07","PRISM-01")

for(i in 1:length(cytokines)){

	cytokine_i <- cytokines[i]
	dat_ii <- subset(dat_i, select = c("sample_ID","timepoint",paste0(cytokine_i)))
	dat_ii <- separate(dat_ii, sample_ID, into = c("indiv","follow"), sep = "_")
	colnames(dat_ii)[4] <- "cyt"

	## calc avg healthy control, place as horizontal line on the graph (no points)
	HC_avg <- mean(subset(dat_ii, timepoint %in% "control")$cyt)

	## only keep non-controls and patients with multiple time points
	dat_ii <- subset(dat_ii, !timepoint %in% "control")
	dat_ii <- subset(dat_ii, indiv %in% dup_tps)

	plot <- ggplot(dat_ii, aes(timepoint, cyt)) +
					geom_point(aes(color = indiv, fill = indiv), size = 2) +
					geom_line(aes(group = indiv, color = indiv), alpha = 0.8) +
					scale_fill_manual(values = c("#fe2c7a","#009093","#531b92","#75d6fe","#ba82ff")) +
					scale_color_manual(values = c("#fe2c7a","#009093","#531b92","#75d6fe","#ba82ff")) +
					geom_hline(yintercept = HC_avg, linetype = "dashed", color = "black") +
					theme_classic() +
					theme(panel.grid.major = element_blank(), 
						  panel.grid.minor = element_blank(),
						  legend.position = "none",
						  legend.title=element_blank(),
						  title = element_text(size = 10),
						  axis.text.y = element_text(size = 9.5),
						  axis.text.x = element_text(size = 9.5),
						  axis.title.x = element_text(size = 10),
						  axis.title.y = element_text(size = 10),
						  panel.spacing = unit(2, "lines")) +
					ggtitle(paste0(cytokine_i)) +
					xlab("") +
					ylab(paste0("concentration (pg/ml)")) 
		pdf(paste0("outputs/",folder,"/byInd_",cytokine_i,".pdf"), height = 2.5, width = 3.5)
		print(plot)
		dev.off()
}



