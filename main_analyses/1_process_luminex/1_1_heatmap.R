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

current = getwd()
folder = "1_process_luminex"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

up_acute <- c("GCSF","IFNA2","IFNG","IL12P70","IL17A","IP10","MCP1","TNFA")
up_acuteHI_T1 <- c("GMCSF","IL1B","IL12P40","IL15","MIP1A")
up_acuteLO_T1 <- c("IL1A","IL4","IL5","IL6","IL8","IL10","IL13","TNFB")
hits <- c(up_acute, up_acuteHI_T1, up_acuteLO_T1)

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
dat <- dat[, colnames(dat) %in% hits]

# set NA values to 0 and join
dat[is.na(dat)] <- 0
dat <- dat[rownames(dat) %in% rownames(md_plot), ]

## get time info
md_plot$timepoint <- factor(md_plot$timepoint, levels = c("control", "acute", "FU-1mo", "FU-3mo", "FU-6mo", "FU-9mo", "FU-12mo", "FU-18mo"))
md_plot$tp_collapse <- md_plot$timepoint
md_plot$tp_collapse <- revalue(md_plot$tp_collapse, c("FU-1mo" = "T1", "FU-3mo" = "T1", "FU-6mo" = "T2", "FU-9mo" = "T2", "FU-12mo" = "T2", "FU-18mo" = "T2"))
md_plot$tp_collapse <- factor(md_plot$tp_collapse, levels = c("control", "acute", "T1", "T2"))

## format to wide
dat$sample_ID <- NULL
dat_w <- t(dat)

## format md
sample_col <- subset(md_plot, select = c(sample_ID, tp_collapse))
sample_col <- separate(sample_col, sample_ID, into = c("individual", NA), remove = FALSE, sep = "_")
rownames(sample_col) <- sample_col$sample_ID

cal_z_score <- function(x){
	 (x - mean(x, na.rm=TRUE)) / sd(x, na.rm=TRUE)
}

data_norm <- t(apply(dat_w, 1, cal_z_score))
sample_col <- subset(sample_col, select = c(tp_collapse, individual))
colnames(sample_col) <- c("group","individual")
sample_col$group <- factor(sample_col$group, levels = c("control","acute","T1","T2"))
my_colour = list(group = c(control = "gray60", acute = "#fe2c7a", T1 = "#009093", T2 = "#531b92"))
sample_col$individual <- NULL

## order
order <- c("DBCS-66-01_control","DBCS-CS-10_control","DBCS-CS-24_control","DBCS-85-01_control","DBCS-HC006_control",
				"BT-MISC-07_acute","PRISM-01_acute","BT-MISC-04_acute","BT-MISC-05_acute","BT-MISC-06_acute","BT-MISC-08_acute",
				"PRISM-01_FU-1mo","BT-MISC-05_FU-3mo","BT-MISC-06_FU-3mo","BT-MISC-07_FU-3mo",
				"PRISM-01_FU-6mo","BT-MISC-06_FU-9mo","BT-MISC-02_FU-9mo","BT-MISC-03_FU-18mo","BT-MISC-04_FU-18mo","PRISM-01_FU-12mo","BT-MISC-01_FU-12mo")
sample_col <- sample_col[order(match(rownames(sample_col), order)), , drop = FALSE]
data_norm <- as.data.frame(data_norm)[order]
length(which(colnames(data_norm)!=rownames(sample_col)))

order_cyt <- c("GCSF","IFNA2","IFNG","IL12P70","IL17A","IP10","MCP1","TNFA","GMCSF","IL1B","IL12P40","IL15","MIP1A","IL1A","IL4","IL5","IL6","IL8","IL10","IL13","TNFB")
data_norm <- data_norm[match(order_cyt, rownames(data_norm)),] 

plot <- pheatmap(as.matrix(data_norm), 
							 cluster_rows = FALSE,
							 cluster_cols = FALSE, 
							 annotation_col = sample_col, 
							 annotation_colors = my_colour, 
							 color = colorRampPalette(brewer.pal(9, "RdPu"))(25),
							 border_color = "white",
							 angle_col = 45,
							 na_col = "gray85")


pdf(paste0("outputs/",folder,"/cytokine_heatmap_orderIndiv_signif.pdf"), height = 5, width = 5.25, useDingbats = FALSE)
print(plot)
dev.off()


