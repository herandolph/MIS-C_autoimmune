library(tidyverse)
library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(gridExtra)
library(data.table)
library(mgsub)
library(ggplot2)
library(ggfortify)
library(ggpubr)
library(egg)

current = getwd()
folder = "5_MAIT_cells"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

## read in 
outs <- read.csv(paste0("inputs/",folder,"/MAIT_cells-by_individual.csv"), header = TRUE)

## plot this over time 
individuals <- c("PRISM-01","BT-MISC-05","BT-MISC-07","Yale-158","Zhang-1066","Zhang-1076","Zhang-1084")
outs <- separate(outs, sample_ID, into = c("individual","timepoint"), remove = FALSE, sep = "_")

out_i <- subset(outs, individual %in% individuals)
out_i$timepoint <- factor(out_i$timepoint, levels = c("acute","FU-1mo","FU-2mo","FU-3mo","FU-6mo","FU-12mo"))
out_i$individual <- factor(out_i$individual, levels = c("BT-MISC-07","Zhang-1084","PRISM-01","Zhang-1076","Yale-158","Zhang-1066","BT-MISC-05"))

cols <- c("#9c9dc3","#d0d1e6","#a6bddb","#74a9cf","#3690c0","#0570b0","#045a8d")
cols2 <- c("#bdbdd7","#e6e6fa","#c4d3e7","#a5c5df","#85b4d5","#769dca","#6d8db2")
out_i$timepoint <- gsub("FU-","",out_i$timepoint)
out_i$timepoint <- factor(out_i$timepoint, levels = c("acute","1mo","2mo","3mo","6mo","12mo"))

plot <- ggplot(out_i, aes(timepoint, prop_MAIT)) +
			geom_line(aes(group = individual, color = individual), alpha = 0.8, size = 1.5) +
			geom_point(aes(fill = individual, color = individual), size = 2.8, shape = 21, alpha = 1) +
			theme_classic() +
			theme(panel.grid.major = element_blank(), 
					  panel.grid.minor = element_blank(),
					  legend.position = "right",
					  legend.title=element_blank(),
					  title = element_text(size = 11),
					  axis.text.y = element_text(size = 11),
					   axis.text.x = element_text(size = 11),
					  axis.title.x = element_text(size = 11),
					  axis.title.y = element_text(size = 11)) +
			ylab("% MAIT cells") +
			scale_color_manual(values = cols) +
			scale_fill_manual(values = cols2) +
			xlab("") +
			ggtitle("proportion of MAIT cells over time") + 
			scale_y_continuous(expand = expansion(mult = c(0.1, 0.1)))

pdf(paste0("outputs/",folder,"/prop_MAIT_over_time.pdf"), height = 2.8, width = 5.5)
print(plot)
dev.off()


