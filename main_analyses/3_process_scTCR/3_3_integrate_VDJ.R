library(Seurat)
library(ggplot2)
library(patchwork)
library(ggrepel)
library(plyr)
library(mgsub)

current = getwd()
folder = "3_process_scTCR"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

## read in RNA data
dat <- readRDS(file = paste0("inputs/2_process_scRNA/MIS-C_Zhang_Hao_et_al.rds"))

## subset T cells
summary(factor(dat$dataset))
summary(factor(dat$predicted.celltype.l2))

## only keep T cell populations with > 500 cells across samples 
T_cell_dat <- subset(dat, subset = predicted.celltype.l2 %in% c("CD4 CTL","CD4 Naive","CD4 TCM","CD4 TEM","CD8 Naive","CD8 TCM","CD8 TEM","Treg","MAIT","dnT","gdT"))
## 163069 cells
T_cell_dat$cell_sample_ID <- paste0(T_cell_dat$cell_ID,"_",T_cell_dat$sample_ID)
RNA_TCR <- T_cell_dat

## read in TCR data
TCR <- read.table(paste0("inputs/",folder,"/paired_mode/MIS-C_TCR_data-pairedMode.txt"), sep = ",", header = TRUE)
TCR_Zhang <- read.table(paste0("inputs/",folder,"/paired_mode/Zhang_TCR_data-pairedMode.txt"), sep = ",", header = TRUE)

## join all
TCR <- rbind(TCR, TCR_Zhang)
table(TCR$cell_sample_ID %in% RNA_TCR$cell_sample_ID)

## join and only keep only non-NA TCR cases
RNA_TCR@meta.data <- join(RNA_TCR@meta.data, TCR, by = "cell_sample_ID")

## switch rownames
RNA_TCR@meta.data$orig.ident <- ifelse(RNA_TCR@meta.data$orig.ident %in% "Zhang", paste0(RNA_TCR@meta.data$individual,"_",RNA_TCR@meta.data$timepoint), RNA_TCR@meta.data$orig.ident)
RNA_TCR@meta.data$orig.ident <- ifelse(grepl("Zhang", RNA_TCR@meta.data$orig.ident), mgsub(RNA_TCR@meta.data$orig.ident, c("acute","FU-1mo"), c("T1","T3")), RNA_TCR@meta.data$orig.ident)
RNA_TCR@meta.data$orig.ident <- ifelse(grepl("Zhang", RNA_TCR@meta.data$orig.ident), mgsub(RNA_TCR@meta.data$orig.ident, c("-"), c("_")), RNA_TCR@meta.data$orig.ident)

rownames(RNA_TCR@meta.data) <- paste0(RNA_TCR@meta.data$orig.ident,"_",RNA_TCR@meta.data$cell_ID)
length(which(colnames(RNA_TCR)!=rownames(RNA_TCR@meta.data)))
summary(factor(RNA_TCR$chain))

Idents(RNA_TCR) <- "chain"
RNA_TCR_s <- subset(RNA_TCR, idents = c("TRA","TRA;TRA;TRB","TRA;TRA;TRB;TRB","TRA;TRB","TRA;TRB;TRB","TRB"))
summary(factor(RNA_TCR_s$chain))
## 132735
summary(factor(RNA_TCR_s$predicted.celltype.l2))

## create UMAP
celltypes <- c("CD4 TCM", "CD4 Naive", "CD4 CTL", "CD4 TEM", "Treg", 
    "CD8 Naive", "CD8 TCM", "CD8 TEM", 
    "dnT", "gdT", "MAIT")
cols <- c("#e62e3a", "#ae1734","#8c4375", "#c12f79", "#f10d56", 
    "#74195C", "#7b4a92", "#311842", 
    "#56508e", "#272565", "#c0afc9")

RNA_TCR_s$cell_ID.1 <- NULL
RNA_TCR_s$sample_ID.1 <- NULL

## add timepoint bins
RNA_TCR_s$timepoint <- factor(RNA_TCR_s$timepoint, levels = c("control","acute","FU-1mo","FU-2mo","FU-3mo","FU-6mo","FU-9mo","FU-12mo","FU-18mo"))
RNA_TCR_s$tp_collapse <- RNA_TCR_s$timepoint
RNA_TCR_s$tp_collapse <- revalue(RNA_TCR_s$tp_collapse, c("FU-1mo"="T1", "FU-2mo"="T1", "FU-3mo"="T1", "FU-6mo"="T2", "FU-9mo"="T2", "FU-12mo"="T2", "FU-18mo"="T2"))
RNA_TCR_s$tp_collapse <- factor(RNA_TCR_s$tp_collapse, levels = c("control","acute","T1","T2"))

## add UMAP IDs
UMAP_dat <- FetchData(RNA_TCR_s, vars = c("cell_sample_ID","UMAP_1", "UMAP_2"))
RNA_TCR_s@meta.data <- join(RNA_TCR_s@meta.data, UMAP_dat, by = "cell_sample_ID")
rownames(RNA_TCR_s@meta.data) <- paste0(RNA_TCR_s@meta.data$orig.ident,"_",RNA_TCR_s@meta.data$cell_ID)

## subset out UMAP coords 
colnames(RNA_TCR_s@meta.data)[c(41,42)] <- c("UMAP1","UMAP2")
RNA_TCR_FINAL <- subset(RNA_TCR_s, subset = UMAP1 > -4 & UMAP2 > -5) ## 131149 cells
Idents(RNA_TCR_FINAL) <- RNA_TCR_FINAL$chain
IDs_interest <- WhichCells(RNA_TCR_FINAL, idents = c("TRA","TRA;TRA;TRB","TRA;TRA;TRB;TRB","TRA;TRB","TRA;TRB;TRB","TRB"))
RNA_TCR_FINAL@meta.data$predicted.celltype.l2 <- factor(RNA_TCR_FINAL@meta.data$predicted.celltype.l2, levels = celltypes)
Idents(RNA_TCR_FINAL) <- RNA_TCR_FINAL$predicted.celltype.l2

## save as cleaned object
saveRDS(RNA_TCR_FINAL, file = paste0("outputs/",folder,"/MIS-C_Zhang_Hao_et_al_TCR_CLEANED.rds"))


