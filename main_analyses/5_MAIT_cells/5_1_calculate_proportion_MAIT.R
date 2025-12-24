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
library(Seurat)

current = getwd()
folder = "5_MAIT_cells"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

## read in 
dat <- readRDS("inputs/3_process_scTCR/MIS-C_Zhang_Hao_et_al_TCR_CLEANED.rds")
dat$V.name <- mgsub(dat$V.name, c("14/","29/"), c("14_","29_"))
Idents(dat) <- dat$chain
IDs_interest <- WhichCells(dat, idents = c("TRA;TRB"))
dat <- subset(dat, cells = IDs_interest)
length(unique(dat@meta.data$sample_ID)) 

## remove outlier
dat <- dat@meta.data
outlier <- c("BT-MISC-06_acute","Zhang-1046_acute","Zhang-1061_acute")
dat <- subset(dat, !sample_ID %in% outlier)
length(unique(dat$sample_ID)) 

## split J chain into alpha and beta
dat <- separate(dat, J.name, sep = ";", into = c("J_alpha","J_beta"), remove = FALSE)
dat <- separate(dat, V.name, sep = ";", into = c("V_alpha","V_beta"), remove = FALSE)

## add col to concatenate V genes and alpha J segment
dat$V_and_J <- paste0(dat$V_alpha,";",dat$J_alpha)

## subset on MAIT cells
MAIT <- subset(dat, V_and_J %in% c("TRAV1-2;TRAJ33", "TRAV1-2;TRAJ20", "TRAV1-2;TRAJ12"))

## number and percent of T cells
n_MAIT <- nrow(MAIT) 
perc_MAIT <- (n_MAIT/nrow(dat)) * 100 

## prep
dat <- subset(dat, select = c(sample_ID, V_and_J))

## calculate proportion of MAIT cells per sample
samples <- unique(dat$sample_ID)

for(i in 1:length(samples)){

	sample_i <- samples[i]

	df_i <- subset(dat, sample_ID %in% paste0(sample_i))
	TCR_i <- c("TRAV1-2;TRAJ33", "TRAV1-2;TRAJ20", "TRAV1-2;TRAJ12")

	## number of cells for that individal
	n_cells <- nrow(df_i)

	## subset on MAIT
	df_i <- subset(df_i, V_and_J %in% TCR_i)
	df_i <- as.data.frame(table(df_i))

	if(nrow(df_i) == 0){
		df_i <- data.frame(sample_ID = sample_i, V_and_J = "TRAV1-2;TRAJ33;TRAJ12;TRAJ20", Num_MAIT = 0)
	}

	sum_MAIT <- sum(df_i$Freq)
	df_i <- data.frame(sample_ID = sample_i, V_and_J = "TRAV1-2;TRAJ33;TRAJ12;TRAJ20", Num_MAIT = sum_MAIT)

	colnames(df_i)[3] <- "Num_MAIT"
	df_i$Num_Tcells <- n_cells

	df_i$Freq_MAIT <- df_i$Num_MAIT / n_cells

	if(i == 1){
		outs <- df_i
	}else{
		outs <- rbind(outs, df_i)
	}
}

outs$prop_MAIT <- outs$Freq_MAIT*100
write.csv(outs, paste0("outputs/",folder,"/MAIT_cells-by_individual.csv"), row.names = FALSE)


