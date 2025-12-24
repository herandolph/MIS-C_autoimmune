library(ggplot2)
library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(Seurat)
library(sctransform)
library(data.table)
options(future.globals.maxSize = 1000 * 1024^2)

current = getwd()
folder = "2_process_scRNA"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

## read in MIS-C data (all 4 batches)
MIS_C <- readRDS(file = paste0("inputs/",folder,"/MIS-C_merged_FILTERED.rds")) ## 177794
colnames(MIS_C@meta.data)[4] <- "library_ID"
colnames(MIS_C@meta.data)[5] <- "sample_ID"

## add meta data
md <- fread(paste0("inputs/",folder,"/MIS-C_md.csv"), data.table = FALSE)
colnames(md)[3] <- "experiment_batch"

## join
MIS_C@meta.data$rownames <- rownames(MIS_C@meta.data)
MIS_C@meta.data <- join(MIS_C@meta.data, md, by = "sample_ID")
rownames(MIS_C@meta.data) <- MIS_C@meta.data$rownames

## create individual ID column
MIS_C@meta.data <- separate(MIS_C@meta.data, sample_ID, into = c("individual","timepoint"), sep = "_", remove = FALSE, extra = "merge")
MIS_C$experiment_batch <- paste0("batch_",MIS_C$experiment_batch)

## add dataset col
MIS_C$dataset <- "MIS-C"

## subset on relevant cols
MIS_C@meta.data <- MIS_C[[c("orig.ident", "nCount_RNA", "nFeature_RNA", "percent.mt", "cell_ID", "sample_ID","individual","experiment_batch","dataset","cohort","phase","timepoint","follow_months")]]

## factor
MIS_C$cell_ID <- factor(MIS_C$cell_ID)
MIS_C$sample_ID <- factor(MIS_C$sample_ID)
MIS_C$individual <- factor(MIS_C$individual)
MIS_C$experiment_batch <- factor(MIS_C$experiment_batch)
MIS_C$cohort <- factor(MIS_C$cohort)
MIS_C$timepoint <- factor(MIS_C$timepoint)
MIS_C$phase <- factor(MIS_C$phase, levels = c("control","acute","follow"))
summary(MIS_C@meta.data)



## read in zhang data
Zhang <- readRDS(file = paste0("inputs/",folder,"/Zhang_FILTERED.rds"))

## subset like above
Zhang_md <- read.csv(paste0("inputs/",folder,"/Zhang_meta_data-NatComms.csv"))
Zhang_md$lib_ID <- NULL
colnames(Zhang_md)[10] <- "experiment_batch"
cell_names <- rownames(Zhang@meta.data)
Zhang@meta.data <- merge(Zhang@meta.data, Zhang_md, by = "sample_ID")
rownames(Zhang@meta.data) <- cell_names

Zhang@meta.data <- Zhang[[c("orig.ident", "nCount_RNA", "nFeature_RNA", "percent.mt", "cell_ID", "sample_ID","individual","experiment_batch","dataset","cohort","phase","timepoint","follow_months")]]

## check cols are the same
colnames(MIS_C@meta.data)
colnames(Zhang@meta.data)

merged <- merge(MIS_C, y = c(Zhang))
summary(factor(merged$dataset))
# MIS-C  Zhang 
# 177794  82562 
## total: 260356

## merge in sample data
length(unique(merged@meta.data$sample_ID)) ## 35 samples

## factor
merged@meta.data$sample_ID <- factor(merged@meta.data$sample_ID)
merged@meta.data$experiment_batch <- factor(merged@meta.data$experiment_batch)
merged@meta.data$individual <- factor(merged@meta.data$individual)
merged@meta.data$dataset <- factor(merged@meta.data$dataset, levels = c("MIS-C","Zhang"))
merged@meta.data$cohort <- factor(merged@meta.data$cohort, levels = c("Genentech","Yale","PRISM","DBCS","Zhang"))
merged@meta.data$phase <- factor(merged@meta.data$phase, levels = c("control","acute","follow"))
merged@meta.data$timepoint <- factor(merged@meta.data$timepoint, levels = c("control","acute","FU-1mo","FU-2mo","FU-3mo","FU-6mo","FU-9mo","FU-12mo","FU-18mo"))
summary(merged@meta.data)
saveRDS(merged, file = paste0("outputs/",folder,"/MIS-C_Zhang_merged.rds"))


