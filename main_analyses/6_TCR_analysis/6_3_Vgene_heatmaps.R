library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)
library(wrapr)
library(ggpubr)
library(pheatmap)
library(RColorBrewer)

current = getwd()
folder = "6_TCR_analysis"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

out_dir <- paste0("outputs/",folder,"/")
p <- c("0.05")

contractions <- c("TRAV41;TRBV5-1","TRAV8-3;TRBV2","TRAV12-3;TRBV20-1","TRAV9-2;TRBV12-4","TRAV26-1;TRBV12-3","TRAV1-2;TRBV15","TRAV1-2;TRBV20-1","TRAV1-2;TRBV6-4","TRAV1-2;TRBV24-1","TRAV20;TRBV5-1")

## combine contractions and expansions into one plot with a shared scale
## 10 contractions, 19 expansions

for(i in 1:length(p)){

	p_i <- p[i]

	## read in 
	dat <- read.csv(paste0("inputs/",folder,"/summary_TCR_usage-Shared-TRA;TRB_ALL_with-metadata.csv"))
	signif <- read.csv(paste0("inputs/",folder,"/p-vals_wilcox-TRA;TRB_ALL_SIGNIF.csv"))
	signif <- subset(signif, select = c("V_chain",paste0("p_",p_i)))
	colnames(signif) <- c("V_chain","p")
	interest <- subset(signif, p %in% "Y")$V_chain

	## subset on type
	contractions <- interest[interest %in% contractions]
	expansions <- interest[!interest %in% contractions]

	## remove outlier
	outlier <- c("BT-MISC-06_acute","Zhang-1046_acute","Zhang-1061_acute")
	dat <- subset(dat, !sample_ID %in% outlier)

	## subset on TCRs of interest
	dat <- subset(dat, V_name %in% c(contractions,expansions))
	dat <- subset(dat, !tp_collapse %in% "T1")
	dat[460,4] <- NA

	## format to wide
	dat_w <- subset(dat, select = c(sample_ID, V_name, gene_usage_Prop))
	dat_w <- reshape(dat_w, idvar = "V_name", timevar = "sample_ID", direction = "wide")
	rownames(dat_w) <- dat_w$V_name; dat_w$V_name <- NULL
	colnames(dat_w) <- gsub("gene_usage_Prop.","",colnames(dat_w))

	## format md
	sample_col <- subset(dat, select = c(sample_ID, tp_collapse, individual))
	sample_col <- sample_col[!duplicated(sample_col$sample_ID), ]
	rownames(sample_col) <- sample_col$sample_ID

	cal_z_score <- function(x){
		 (x - mean(x, na.rm=TRUE)) / sd(x, na.rm=TRUE)
	}
				 
	data_norm <- t(apply(dat_w, 1, cal_z_score))
	sample_col <- subset(sample_col, select = c(tp_collapse, individual))
	colnames(sample_col) <- c("group","individual")
	sample_col$group <- factor(sample_col$group, levels = c("control","acute","T1","T2"))
	my_colour = list(group = c(control = "gray65", acute = "#fe2c7a", T2 = "#531b92"))
	sample_col$individual <- NULL

	## order
	order <- c("DBCS-CS-25_control","DBCS-36-01_control","DBCS-CS-24_control","DBCS-38-01_control","DBCS-31-01_control","DBCS-CS-26c_control",
				"PRISM-01_acute","BT-MISC-05_acute","BT-MISC-07_acute","BT-MISC-08_acute","Yale-149_acute","Yale-158_acute","Zhang-1066_acute","Zhang-1076_acute","Zhang-1084_acute",
				"PRISM-01_FU-6mo","PRISM-01_FU-12mo","BT-MISC-02_FU-9mo","BT-MISC-06_FU-9mo","BT-MISC-01_FU-12mo","BT-MISC-03_FU-18mo","BT-MISC-04_FU-18mo")
	order <- order[order %in% rownames(sample_col)]
	sample_col <- sample_col[order(match(rownames(sample_col), order)), , drop = FALSE]
	data_norm <- as.data.frame(data_norm)[order]
	length(which(colnames(data_norm)!=rownames(sample_col)))

	cols <- scales::viridis_pal(option = "rocket")(25)[4:25]

	plot2 <- pheatmap(as.matrix(data_norm), 
							 cluster_rows = TRUE,
							 cluster_cols = FALSE, 
							 annotation_col = sample_col, 
							 annotation_colors = my_colour, 
							 color = cols,
							 border_color = "gray10",
							 angle_col = 45,
							 na_col = "gray85")

	pdf(paste0(out_dir,"TCR_heatmap_pval",p_i,"_combined.pdf"), height = 7, width = 8, useDingbats = FALSE)
	print(plot2)
	dev.off()
}



