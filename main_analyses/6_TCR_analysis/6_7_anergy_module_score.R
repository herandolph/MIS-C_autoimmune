library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)
library(Seurat)
library(wrapr)
library(ggpubr)
library(mgsub)
library(escape)
library(UCell)
library(ggplot2)
library(ggbeeswarm)

current = getwd()
folder = "6_TCR_analysis"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

out_dir <- paste0("outputs/",folder,"/")

## read in 
dat <- readRDS("inputs/3_process_scTCR/MIS-C_Zhang_Hao_et_al_TCR_CLEANED.rds")
dat$V.name <- mgsub(dat$V.name, c("14/","29/","23/","36/"), c("14_","29_","23_","36_"))
Idents(dat) <- dat$chain
IDs_interest <- WhichCells(dat, idents = c("TRA;TRB"))
dat <- subset(dat, cells = IDs_interest)
summary(dat@meta.data$tp_collapse)

## remove outlier
outlier <- c("BT-MISC-06_acute","Zhang-1046_acute","Zhang-1061_acute")
keep <- unique(dat@meta.data$sample_ID)[!unique(dat@meta.data$sample_ID) %in% outlier]
dat <- subset(dat, subset = sample_ID %in% keep)
length(unique(dat@meta.data$sample_ID)) ## 32

## TCRs of interest are those that are expanded
set.seed(2024)
expanded_TCRs <- read.csv(paste0("inputs/",folder,"/TCRexpansions_SARS-CoV-2andAutoAg_epitopes.csv"))$x

vdjdb <- read.csv(paste0("inputs/",folder,"/VDJdb_whole_database.csv"))
SARSCoV2_TCRs <- unique(subset(vdjdb, Pathology %in% "SARS-CoV-2")$V.name)

## keep SARS-CoV-2 TCRs that we find in our data
SARSCoV2_TCRs <- unique(SARSCoV2_TCRs[SARSCoV2_TCRs %in% dat@meta.data$V.name])
SARSCoV2_TCRs_samp <- sample(SARSCoV2_TCRs, size = length(expanded_TCRs) * 3, replace = FALSE)
combined_TCRs <- unique(c(SARSCoV2_TCRs_samp, expanded_TCRs))


## only keep TCRs in control group and expanded group
Idents(dat) <- dat@meta.data$V.name
sub_dat <- subset(dat, idents = combined_TCRs)
length(unique(sub_dat@meta.data$V.name)) ## 48

## add meta data column for expanded vs not
sub_dat@meta.data$group <- ifelse(sub_dat@meta.data$V.name %in% expanded_TCRs, "expanded_autoimmune", "SARS-CoV-2_ctl")
sub_dat@meta.data$group <- factor(sub_dat@meta.data$group, levels = c("expanded_autoimmune", "SARS-CoV-2_ctl"))
Idents(sub_dat) <- sub_dat@meta.data$tp_collapse
Idents(sub_dat) <- sub_dat@meta.data$group
DefaultAssay(sub_dat) <- "SCT"

## genesets
data("escape.gene.sets", package = "escape")
gene.sets <- escape.gene.sets
Anergy <- gene.sets[names(gene.sets) %in% c("Anergy")]

## calculate signatures
signatures <- list(Anergy_signature = Anergy)
dat_MS <- AddModuleScore_UCell(sub_dat, features = signatures, name = NULL)

## plot module score over time point bins
df <- dat_MS@meta.data
types <- c("Anergy")

for(i in 1:length(types)){

    type_i <- types[[i]]
    df_i <- subset(df, select = c("tp_collapse", "group", "predicted.celltype.l1", paste0(type_i,"_signature")))
    df_i$group <- factor(df_i$group, levels = c("SARS-CoV-2_ctl", "expanded_autoimmune"))
    colnames(df_i)[4] <- "signature"
    comparisons <- list(rev(c("expanded_autoimmune", "SARS-CoV-2_ctl")))

    plot <- ggplot(df_i, aes(group, signature)) +
                geom_quasirandom(width = 0.4, alpha = 0.4, size = 0.8, color = "grey70") +
                geom_boxplot(alpha = 1, outlier.shape = NA, fill = "white", width = 0.2, color = "grey0") +
                facet_wrap(facets = "tp_collapse", ncol = 4) +
                ylab(paste0("module signature")) + 
                theme_classic() +
                theme(panel.grid.minor = element_blank(),
                  panel.grid.major = element_blank(),
                  legend.position = "none",
                  axis.title.x=element_blank(),
                  panel.background = element_rect(fill = 'white'),
                  axis.title.y=element_text(size = 12),
                  axis.text.y=element_text(size = 12),
                  axis.text.x=element_text(size = 12, angle = 45, hjust = 1, vjust = 1),
                  plot.title = element_text(size = 12),
                  strip.background=element_blank(),
                  strip.text = element_text(size = 11),
                  panel.spacing = unit(1, "lines")) +
                scale_fill_manual(values = "grey50") +
                scale_color_manual(values = "grey50") +
                stat_compare_means(comparisons = comparisons, size = 4, method = "wilcox.test") +
                scale_x_discrete(labels = c("SARS-CoV-2_ctl" = "background\nTCRs", "expanded_autoimmune" = "autoimmune\nTCRs")) +
                ggtitle(paste0(type_i))

    pdf(paste0(out_dir,"module_score_",type_i,".pdf"), width = 6.5, height = 4)
    print(plot)
    dev.off()
}


