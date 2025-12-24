library(tidyr)
library(reshape2)
library(plyr)
library(dplyr)
library(grid)
library(gridExtra)
library(data.table)
library(mgsub)
library(immunarch)

current = getwd()
folder = "6_TCR_analysis"
setwd(current)
system(paste0("mkdir -p outputs/",folder,"/"))

out_dir <- paste0("outputs/",folder,"/")

## read in data
dat <- read.csv(paste0("inputs/",folder,"/summary_TCR_usage-Shared-TRA;TRB_ALL_with-metadata.csv"))
signif <- read.csv(paste0("inputs/",folder,"/p-vals_wilcox-TRA;TRB_ALL_SIGNIF.csv"))
interest <- subset(signif, p_0.10 %in% "Y")$V_chain
interest_05 <- subset(signif, p_0.05 %in% "Y")$V_chain

## read in database info
## https://vdjdb.cdr3.net/search
vdjdb <- dbLoad(paste0("inputs/",folder,"/VDJdb_paired.tsv"), "vdjdb-search", .species = "HomoSapiens")

## process vdjdb data
## only keep paired TCR entries -- this is designated by a duplicate complex.id
vdjdb <- vdjdb %>% group_by(complex.id) %>% filter(n() == 2)

vdjdb$V <- mgsub(vdjdb$V, c("\\*0.",":0.","-0"), c("","","-"))
vdjdb$J <- mgsub(vdjdb$J, c("\\*0.",":0.","-0"), c("","","-"))

vdjdb_A <- as.data.frame(subset(vdjdb, select = c(complex.id, Gene, CDR3, V, J)))
vdjdb_B <- as.data.frame(subset(vdjdb, select = c("complex.id","MHC A","MHC B","MHC class","Epitope","Epitope gene","Reference","Meta","Score", "Pathology")))
vdjdb_B <- vdjdb_B[!duplicated(vdjdb_B$complex.id), ]

## for each A col, append each paired row to each other
nums <- unique(vdjdb$complex.id)
for(i in 1:length(nums)){

	num_i <- nums[i]

	vdj_i <- subset(vdjdb_A, complex.id %in% num_i)
	vdj_ii <- as.data.frame(vdj_i %>% 
			  group_by(complex.id) %>%  
			  summarise(Chain = paste(Gene, collapse = ";"), 
			  	        CDR3.aa = paste(CDR3, collapse = ";"), 
			  	        V.name = paste(V, collapse = ";"), 
			  	        J.name = paste(J, collapse = ";")))
	vdj_ii$complex.id <- num_i
	vdj_ii <- vdj_ii %>% select(complex.id, everything())

	if(i == 1){
		vdj_coll <- vdj_ii
	}else{
		vdj_coll <- rbind(vdj_coll, vdj_ii)
	}
}

vdjdb_coll <- join(vdj_coll, vdjdb_B, by = "complex.id")
vdjdb_coll$V.name <- gsub("/","_",vdjdb_coll$V.name)

## subset and remove duplicates 
vdjdb_format <- subset(vdjdb_coll, select = c("CDR3.aa", "V.name", "J.name", "Pathology", "MHC A", "MHC B", "MHC class", "Epitope", "Epitope gene", "Reference", "Meta"))
vdjdb_format <- vdjdb_format[!duplicated(vdjdb_format), ]

write.csv(vdjdb_format, paste0(out_dir,"VDJdb_whole_database.csv"))

