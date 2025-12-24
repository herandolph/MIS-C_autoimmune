library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)
library(wrapr)
library(ggpubr)

current = getwd()
folder = "5_MAIT_cells"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

out_dir <- paste0("outputs/",folder,"/")

conv <- read.csv(paste0("inputs/",folder,"/conv_file_pSTAT.csv"))
gatings <- c("MAIT_strict")

pSTAT <- read.csv(paste0("inputs/",folder,"/pSTAT_means.csv"))

md <- read.csv(paste0("inputs/",folder,"/_MIS-C_meta_data.csv"))
md <- subset(md, select = c(sample_ID, tp_collapse))

for(i in 1:length(gatings)){

	gating_i <- gatings[i]

	## read in 
	dat <- subset(pSTAT, Population %in% paste0(gating_i))
	dat <- join(dat, conv, by = "FCS_name")
	dat <- dat[complete.cases(dat), ]
	dat <- separate(dat, channel, sep = "_", into = c("metal","target"))
	dat$metal <- NULL; dat$FCS_name <- NULL; dat$Population <- NULL
	
	## format to wide
	dat_w <- subset(dat, select = c(sample_ID, target, mean_channel))
	dat_w <- reshape(dat_w, idvar = "target", timevar = "sample_ID", direction = "wide")
	rownames(dat_w) <- dat_w$target; dat_w$target <- NULL
	colnames(dat_w) <- gsub("mean_channel.","",colnames(dat_w))

	rm <- c("HC014_control","HC005_control","HC001_control","HC004_control","HC003_control")
	dat <- dat[!dat$sample_ID %in% rm,]
	dat_w <- dat_w[, !colnames(dat_w) %in% rm]

	## remove batch effect
	batch1 <- c("DBCS-CS-24_control","DBCS-38-01_control","DBCS-31-01_control","DBCS-CS-26c_control","Yale-149_acute","Yale-158_acute","Yale-158_FU-2mo","Yale-149_FU-2mo")
	dat$batch <- ifelse(dat$sample_ID %in% batch1, "batch2","batch1")
	dat$batch <- factor(dat$batch, levels = c("batch1","batch2"))
	md_batch <- subset(dat, select = c(sample_ID, batch))
	md_batch <- md_batch[!duplicated(md_batch), ]
	dat_t <- t(dat_w)
	length(which(rownames(dat_t)!=md_batch$sample_ID))

	# loop over each cytokine column to regress out the batch effect
	dat_corrected <- c()
	for(j in 1:ncol(dat_t)){
	      
		fit <- lm(dat_t[,j] ~ 0 + md_batch$batch, na.action = na.exclude)

		## get residuals, avg batch effect
		residuals <- residuals(fit)
		avg_batch_effect <- rowMeans(t(as.data.frame(fit$coefficients)))

		## add average capture effect back into residuals 
		adjusted_values <- apply(as.data.frame(residuals), 2, function(x){x + avg_batch_effect})

		if(j == 1){
			dat_corrected <- adjusted_values
		}else{
			dat_corrected <- cbind(dat_corrected, adjusted_values)
		}
	}

	colnames(dat_corrected) <- colnames(dat_t)
	rownames(dat_corrected) <- rownames(dat_t)
	dat_corrected <- t(dat_corrected)

	write.csv(dat_corrected, paste0(out_dir,"pSTAT_batchCorrected_",gating_i,".csv"))
}


