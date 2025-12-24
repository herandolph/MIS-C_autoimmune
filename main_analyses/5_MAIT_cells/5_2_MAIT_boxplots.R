library(tidyverse)
library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(gridExtra)
library(data.table)
library(ggplot2)
library(ggfortify)
library(ggpubr)
library(egg)
library(mgsub)
library(ggbeeswarm)

current = getwd()
folder = "5_MAIT_cells"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

df <- read.csv(paste0("inputs/",folder,"/MAIT_cells-by_individual.csv"), header = TRUE)
df <- separate(df, sample_ID, into = c("individual","timepoint"), remove = FALSE, sep = "_")

## read in 
md <- read.csv(paste0("inputs/",folder,"/_MIS-C_meta_data.csv"))
md <- subset(md, select = c(sample_ID, sex))
md$sex <- factor(md$sex, levels = c("male","female"))
df <- join(df, md, by = "sample_ID")

# categorical
df$tp_collapse <- df$timepoint
df$tp_collapse <- revalue(df$tp_collapse, c("FU-1mo"="T1", "FU-2mo"="T1", "FU-3mo"="T1", "FU-6mo"="T2", "FU-9mo"="T2", "FU-12mo"="T2", "FU-18mo"="T2"))
df$tp_collapse <- factor(df$tp_collapse, levels = c("control","acute","T1","T2"))

## add p
my_comparisons2 <- list( c("acute", "T2"), c("acute", "T1"), c("T1", "T2") )
my_comparisons2 <- list( c("control", "acute"), c("control", "T1"), c("control", "T2") )

## plot 
p1 <- ggplot(df, aes(tp_collapse, prop_MAIT)) +
				geom_quasirandom(aes(fill = tp_collapse, color = tp_collapse), size = 1.9, alpha = 0.5, width = 0.35, shape = 21) +
				scale_fill_manual(values = c("#93a5b3","#5499c0","#045a8d","#515672")) +
				scale_color_manual(values = c("#93a5b3","#5499c0","#045a8d","#515672")) +
				#stat_summary(fun.y=mean, geom="line", size=1.5, aes(color = tp_collapse, group = 1)) +
				stat_summary(fun = "mean", geom = "segment", mapping = aes(xend=..x.. - 0.25, yend=..y.., color = tp_collapse), size = 1.2) +
  				stat_summary(fun = "mean", geom = "segment", mapping = aes(xend=..x.. + 0.25, yend=..y.., color = tp_collapse), size = 1.2) +
				theme_classic() +
				theme(panel.grid.major = element_blank(), 
					  panel.grid.minor = element_blank(),
					  legend.position = "right",
					  legend.title=element_blank(),
					  title = element_text(size = 8),
					  axis.text.y = element_text(size = 10),
					  axis.title.x = element_text(size = 10),
					  axis.title.y = element_text(size = 10)) +
				scale_x_discrete(labels = c("control","acute","early\nFU","late\nFU")) + 
				stat_compare_means(comparisons = my_comparisons2, size = 3) +
				xlab("") +
				ylab("% repertoire") +
				ggtitle("TRAV1-2;TRAJ33+ cells") + 
				scale_y_continuous(expand = expansion(mult = c(0.1, 0.12)))

plots <- ggarrange(p1, ncol = 1, nrow = 1)
ggsave(paste0("outputs/",folder,"/MAIT_timepoint.pdf"), plots, device = "pdf", width = 3.5, height = 2.8)


