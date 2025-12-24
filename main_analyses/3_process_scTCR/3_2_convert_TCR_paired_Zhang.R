library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)
library(immunarch)
library(wrapr)

current = getwd()
folder = "3_process_scTCR"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

## read in TCR and get paired info 
dat <- repLoad(paste0("inputs/",folder,"/_Zhang_raw"), .mode = "paired")
dat <- dat$data
dat_df <- bind_rows(dat, .id = "sample_ID")

## keep only specific info
dat_df <- subset(dat_df, select = c(Barcode, sample_ID, chain, CDR3.nt, CDR3.aa, V.name, D.name, J.name, Sequence, C.name, CDR1.nt, CDR2.nt, CDR1.aa, CDR2.aa, FR1.aa, FR2.aa, FR3.aa, FR4.aa))

## switch IDs
colnames(dat_df)[2] <- "lib_ID"
dat_df$lib_ID <- gsub("_filtered_contig_annotations","",dat_df$lib_ID)
dat_df$lib_ID <- gsub("TCR_","Zhang_",dat_df$lib_ID)
md <- read.csv(paste0("inputs/",folder,"/Zhang_meta_data-NatComms.csv"))
md <- subset(md, select = c(lib_ID, sample_ID))
dat_df <- join(dat_df, md, by = "lib_ID")

## keep new sample names
dat_df <- subset(dat_df, select = c(Barcode, sample_ID, chain, CDR3.nt, CDR3.aa, V.name, D.name, J.name, Sequence, C.name, CDR1.nt, CDR2.nt, CDR1.aa, CDR2.aa, FR1.aa, FR2.aa, FR3.aa, FR4.aa))

## total = 41245
for(i in 1:nrow(dat_df)){

    df_i <- dat_df[i, ]
    ID_i <- df_i$sample_ID

    ## split barcode and transfer to long
    barcodes <- as.data.frame(unlist(strsplit(as.character(df_i$Barcode), ";", perl = TRUE)))
    colnames(barcodes) <- "cell_ID"
    barcodes$sample_ID <- ID_i
    df_i$Barcode <- NULL

    ## merge
    barcodes <- join(barcodes, df_i, by = "sample_ID", type = "left")

    if(i == 1){
        TCR_long <- barcodes
    }else{
        TCR_long <- rbind(TCR_long, barcodes)
    }
}
dim(TCR_long) # [1] 42523    18

## create unique cell_ID-sample_ID col for merge
TCR_long$cell_sample_ID <- paste0(TCR_long$cell_ID, "_", TCR_long$sample_ID)
TCR_long <- TCR_long %>% relocate(cell_sample_ID)
TCR_long <- TCR_long[!duplicated(TCR_long$cell_sample_ID), ]
length(unique(TCR_long$cell_sample_ID)) # 42523

write.table(TCR_long, paste0("outputs/",folder,"/Zhang_TCR_data-pairedMode.txt"), sep = ",", quote = FALSE, row.names = FALSE)




