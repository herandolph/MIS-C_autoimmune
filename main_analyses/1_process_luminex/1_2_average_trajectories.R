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

## normalize data
dat$sample_ID <- NULL
dat <- t(dat)
tab = dat[which(rownames(dat) %in% hits), ]

cal_z_score <- function(x){
	 (x - mean(x, na.rm=TRUE)) / sd(x, na.rm=TRUE)
}

tab_norm <- t(apply(tab, 1, cal_z_score))

plot_template = data.frame(tp_collapse = c("control","acute","early_FU","late_FU"), time = c(0,1,2,3))
plot_template$tp_collapse = factor(plot_template$tp_collapse, levels = unique(plot_template$tp_collapse))

## plot trajectory for all clusters
plots_list <- list()
types <- list(up_acute, up_acuteHI_T1, up_acuteLO_T1)
names(types) <- c("up_acute", "up_acuteHI_T1", "up_acuteLO_T1")
cols <- c("#1b9e77","#d95f02","#7570b3")
timepoints <- c("control","acute","T1","T2")

for(i in 1:length(types)){

	out <- plot_template
	type_i <- as.character(unlist(types[i]))
	name_i <- names(types)[i]
	col_i <- cols[i]
    chunk <- tab_norm[rownames(tab_norm) %in% type_i, ]

    title = paste0("cluster ",name_i,", ",nrow(chunk)," cytokines")

    for(j in 1:length(timepoints)){
    	timepoint_j <- timepoints[j]
    	samples_j <- subset(md_plot, tp_collapse %in% timepoint_j)$sample_ID
    	chunk_j <- chunk[, colnames(chunk) %in% samples_j]

    	## for each cytokine, average across controls
    	chunk_jAvg <- as.data.frame(rowMeans(chunk_j))

    	## then average across cytokines/calculate other metrics
    	mean_j = as.vector(apply(chunk_jAvg, 2, mean))
	    sd_j = as.vector(apply(chunk_jAvg, 2, sd))
	    sem_j = as.vector(apply(chunk_jAvg, 2, sd)/sqrt(nrow(chunk_jAvg)))
	    CI_low_j = as.vector(apply(chunk_jAvg, 2, function(x){quantile(x,0.025)}))
	    CI_high_j = as.vector(apply(chunk_jAvg, 2, function(x){quantile(x,0.975)}))

	    if(j == 1){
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

plot <- ggplot(out_all) + 
			geom_point(aes(x = time, y = mean, color = type, fill = type), size = 2.5, show.legend = F) + 
			geom_line(aes(x = time, y = mean, color = type), size = 0.75) + 
			geom_ribbon(aes(x = time, ymin = mean - sd, ymax = mean + sd, color = type, fill = type), alpha = 0.2, color = NA) + 
			theme_bw() + 
			xlab("") + 
			ylab("mean z-score\nconcentration") +
			theme(legend.position="right",
					axis.text.y   = element_text(size=14),
					axis.text.x   = element_text(size=14),
					axis.title.y  = element_text(size=14),
					axis.title.x  = element_text(size=14),
					panel.background = element_blank(),
					panel.grid.major = element_blank(),
					panel.grid.minor = element_blank(),
					axis.line = element_line(colour = "black"),
					panel.border = element_rect(colour = "black", fill=NA, size=0.75,linetype="solid"),
					legend.title=element_blank(),
					legend.text=element_text(size=12),
					legend.key.size = unit(1, 'lines')
			) + 
			scale_fill_manual(values = cols, labels = c("acute-specific","persistent low","persistent high")) +
			scale_color_manual(values = cols, labels = c("acute-specific","persistent low","persistent high")) +
			scale_x_continuous(labels = c("control","acute","early FU","late FU")) 

pdf(paste0("outputs/",folder,"/cluster_trajectories_COMBINED.pdf"), height = 3, width = 6, useDingbats = FALSE)
print(plot)
dev.off()

lengths(types)
#     up_acute up_acuteHI_T1 up_acuteLO_T1 
#            8             5             8 


