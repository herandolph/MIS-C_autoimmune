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
library(SeuratDisk)
options(future.globals.maxSize = 1000 * 1024^2)

current = getwd()
folder = "2_process_scRNA"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

merged <- readRDS(paste0("inputs/",folder,"/MIS-C_Zhang_merged.rds"))

## factor
merged@meta.data$sample_ID <- factor(merged@meta.data$sample_ID)
merged@meta.data$experiment_batch <- factor(merged@meta.data$experiment_batch)
merged@meta.data$individual <- factor(merged@meta.data$individual)
merged@meta.data$dataset <- factor(merged@meta.data$dataset, levels = c("MIS-C","Zhang"))
merged@meta.data$cohort <- factor(merged@meta.data$cohort, levels = c("Genentech","Yale","PRISM","DBCS","Zhang"))
merged@meta.data$phase <- factor(merged@meta.data$phase, levels = c("control","acute","follow"))
merged@meta.data$timepoint <- factor(merged@meta.data$timepoint, levels = c("control","acute","FU-1mo","FU-2mo","FU-3mo","FU-6mo","FU-9mo","FU-12mo","FU-18mo"))
summary(merged@meta.data)

## split by dataset 
merged_list <- SplitObject(merged, split.by = "dataset")

## run SCtransform separately
merged_list[["MIS-C"]] <- SCTransform(merged_list[["MIS-C"]], vars.to.regress = c("percent.mt","experiment_batch","individual","cohort","phase"))
merged_list[["Zhang"]] <- SCTransform(merged_list[["Zhang"]], vars.to.regress = c("percent.mt","experiment_batch","individual","phase"))
saveRDS(merged_list, file = paste0("outputs/",folder,"/MIS-C_afterSCTransform.rds"))

## integration
features <- SelectIntegrationFeatures(object.list = merged_list, nfeatures = 3000)
merged_list <- PrepSCTIntegration(object.list = merged_list, anchor.features = features)

anchors <- FindIntegrationAnchors(object.list = merged_list, normalization.method = "SCT", anchor.features = features)

integrated <- IntegrateData(anchorset = anchors, normalization.method = "SCT")
DefaultAssay(integrated) <- "integrated"

saveRDS(integrated, file = paste0("outputs/",folder,"/MIS-C_withIntegration.rds"))

# run standard workflow
integrated <- ScaleData(integrated) 
integrated <- RunPCA(integrated, npcs = 30)
integrated <- RunUMAP(integrated, dims = 1:30, seed.use = 2024)
integrated <- FindNeighbors(integrated, dims = 1:20)
integrated <- FindClusters(integrated, resolution = 0.5)

integrated@meta.data$phase <- factor(integrated@meta.data$phase, levels = c("control","acute","follow"))
integrated@meta.data$experiment_batch <- factor(integrated@meta.data$experiment_batch)
integrated@meta.data$individual <- factor(integrated@meta.data$individual)
integrated@meta.data$dataset <- factor(integrated@meta.data$dataset, levels = c("MIS-C","IAV","IFN_memory","Zhang"))
integrated@meta.data$cohort <- factor(integrated@meta.data$cohort, levels = c("Genentech","Yale","PRISM","DBCS","IAV","IFN_memory","Zhang"))
integrated@meta.data$timepoint <- factor(integrated@meta.data$timepoint, levels = c("control","acute","FU-1mo","FU-2mo","FU-3mo","FU-6mo","FU-9mo","FU-12mo","FU-18mo"))

saveRDS(integrated, file = paste0("outputs/",folder,"/MIS-C_withClusters.rds"))


## now do label transfer
## dataset from https://satijalab.org/seurat/ ##  
reference <- LoadH5Seurat(paste0("inputs/",folder,"/pbmc_multimodal.h5seurat"))

anchors <- FindTransferAnchors(
  reference = reference,
  query = integrated,
  normalization.method = "SCT",
  reference.reduction = "spca",
  dims = 1:50
)

dat <- MapQuery(
  anchorset = anchors,
  query = integrated,
  reference = reference,
  refdata = list(
    celltype.l1 = "celltype.l1",
    celltype.l2 = "celltype.l2",
    predicted_ADT = "ADT"
  ),
  reference.reduction = "spca", 
  reduction.model = "wnn.umap"
)

dat@meta.data$grouped <- "other"

## monocytes
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 == "CD16 Mono", "CD16_monocytes", dat@meta.data$grouped)
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 == "CD14 Mono", "CD14_monocytes", dat@meta.data$grouped)

## CD4
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 %in% c("CD4 CTL","CD4 Naive","CD4 Proliferating","CD4 TCM","CD4 TEM","Treg"), "CD4_T", dat@meta.data$grouped)

## CD8
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 %in% c("CD8 Naive","CD8 Proliferating","CD8 TCM","CD8 TEM"), "CD8_T", dat@meta.data$grouped)

## B
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 %in% c("B intermediate","B memory","B naive"), "B", dat@meta.data$grouped)

## NK
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 %in% c("NK","NK Proliferating","NK_CD56bright"), "NK", dat@meta.data$grouped)

## DC
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 %in% c("ASDC","cDC1","cDC2","pDC"), "DC", dat@meta.data$grouped)
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 %in% c("Eryth"), "erythrocyte", dat@meta.data$grouped)
dat@meta.data$grouped <- ifelse(dat@meta.data$predicted.celltype.l2 %in% c("Platelet"), "platelet", dat@meta.data$grouped)

dat@meta.data$grouped <- factor(dat@meta.data$grouped)

saveRDS(dat, file = paste0("outputs/",folder,"/MIS-C_Zhang_Hao_et_al.rds"))

