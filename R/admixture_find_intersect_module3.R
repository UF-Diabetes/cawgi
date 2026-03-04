################################################
#######     AdmixtureFindIntersect.R     #######
################################################
# Authors: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Created: Apr/25/2022
# Last update: Apr/25/2022

# This script is to create a vector with the SNPs present in both reference and study datasets

# This script is to compare reference vs study in step 1 of Admixture section.
# This script is to Modify Reference_extract.bim coordinates from HG37 to HG38 using Study_extract.bim.
# Also this script removes the repeated snps in the study_extract according to the following premise:
# If there is 2 rsIDs, retain both but modifying the alleles to have the same alleles reported in reference_extract

################################################
# Libraries
library("optparse")
library(stringr)
library(dplyr)
library(foreach)
library(doParallel)


################################################
### definition of the inputs

option_list=list(
  make_option(c("-r","--reference_file"),type="character", default = NULL, help="reference bim file of the study"),
  make_option(c("-s","--study_file"),type="character", default = NULL, help="study bim file"),
  #make_option(c("-m","--map"),type="character", default = NULL, help="Map of the calls"),
  #make_option(c("-o","--output_file"),type="character", default="SNPs_toRetain", help="Output file name"),
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
  
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)

################################################
# Loading data
print("#-------------------------#")
print("Processing data, please wait...")

referencefile <- read.delim(file=opt$reference_file[-9884381], header=F)
#referencefile <- read.delim("/orange/brusko/leobalzano/UFDIchip/Admixture/src/all_hg38.bim"[-9884381], header = F)
#dim(referencefile)
#head(referencefile)

####
studyfile <- read.delim(file=opt$study_file, header=F)
#studyfile <-read.delim ("/orange/brusko/leobalzano/UFDIchip/QC69_70_71_72_73/AxiomGT1.calls_rsids_pids_step18_no_duplicates.bim", header=F)
#dim(studyfile)
#head(studyfile)


ref_to_match <- referencefile[,c(1,4,5,6)]
head(ref_to_match)
study_to_match<-studyfile[,c(1,4,5,6)]
head(study_to_match)

intersection <- inner_join(study_to_match, ref_to_match)
head(intersection)
dim(study_to_match);dim(ref_to_match);dim(intersection)

stuff <- subset(referencefile, V4 %in% intersection$V4)
dim (stuff)

intersection2 <- merge(intersection,stuff[,c(1,2,4,5,6)], by = c("V1","V4","V5","V6"))
head(intersection2)

intersection3 <- merge(intersection2,studyfile[,c(1,2,4,5,6)], by = c("V1","V4","V5","V6"))
head (intersection3)
# Remove G<-->C and A<-->T SNPs

intersection3$A1_A2 <- paste0(intersection3$V5,":",intersection3$V6)
dim(intersection3)

intersection3_nopotentialflips <- filter(intersection3, A1_A2 != "G:C")
dim(intersection3_nopotentialflips)
intersection3_nopotentialflips2 <- filter(intersection3_nopotentialflips, A1_A2 != "C:G")
dim(intersection3_nopotentialflips2)
intersection3_nopotentialflips3 <- filter(intersection3_nopotentialflips2, A1_A2 != "A:T")
dim(intersection3_nopotentialflips3)
intersection3_nopotentialflips4 <- filter(intersection3_nopotentialflips3, A1_A2 != "T:A")
dim(intersection3_nopotentialflips4)

rename_study_map <- intersection3_nopotentialflips4[,c(2,6)]
dim(rename_study_map)

intersection_ids <- intersection3_nopotentialflips4[,6]
length(intersection_ids)


stuff2 <- subset(referencefile, V2 %in% intersection3_nopotentialflips4$V2.x)
print("dim(intersection3_nopotentialflips4)")
print(dim(intersection3_nopotentialflips4))

print("dim(stuff2)")
print (dim(stuff2))

stuff3<-merge (stuff2,intersection3_nopotentialflips4, by.x=2,by.y=5)
dim(stuff2);dim(intersection3_nopotentialflips4 );dim(stuff3)

rename_reference_map <- stuff3[,c(1,11)]

intersection_pos <- stuff3[,1]

print("#-------------------------#")
print("Saving the output files")
filename=paste(opt$dir,"/","intersection",".txt",sep='')
print("filename")
print(filename)

write.table(intersection_ids,file=filename,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)


filename2=paste(opt$dir,"/","rename_study_map",".txt",sep='')
print("filename2")
print(filename2)

write.table(rename_study_map,file=filename2,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)

filename3=paste(opt$dir,"/","intersection_for_reference",".txt",sep='')
print("filename3")
print(filename3)

write.table(intersection_pos,file=filename3,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)

filename4=paste(opt$dir,"/","rename_reference_map",".txt",sep='')
print("filename4")
print(filename4)

write.table(rename_reference_map,file=filename4,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)

print("#-------------------------#")
print("SNPs set successfully saved!")

# END














