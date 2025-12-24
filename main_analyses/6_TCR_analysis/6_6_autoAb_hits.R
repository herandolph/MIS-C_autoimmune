library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)
library(wrapr)
library(ggpubr)
library(mgsub)

current = getwd()
folder = "6_TCR_analysis"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

out_dir <- paste0("outputs/",folder,"/")

vdjdb <- read.csv(paste0("inputs/",folder,"/VDJdb_whole_database.csv"))
interest <- read.csv(paste0("inputs/",folder,"/TCRexpansions_SARS-CoV-2andAutoAg_epitopes.csv"))$x

autoAgs <- list()
for(i in 1:length(interest)){

	TCR_i <- interest[i]
	vdjdb_i <- subset(vdjdb, V.name %in% TCR_i)

	autoAg <- subset(vdjdb_i, Pathology %in% "HomoSapiens")$Epitope.gene
	
	autoAgs[[i]] <- autoAg
	names(autoAgs)[i] <- TCR_i
}

autoAgs