################################################
#####     AffyIDsforVCF_Conversion_MS.R     ####
################################################
# Authors: Melanie Shapiro, Leandro Balzano-Nogueira
# mshapir@ufl.edu, leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Last update: Apr/07/2022

# This script is to rename the SNPs to affyIDs.

# This script is for step 17 of QC processing of the UFDIchip data processing pipeline.
################################################
# UPDATE
# Author: Jeremy R B Newman
# jrbnewman@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Last update: May/14/2025

# Updated to allow user to specify number of header rows to skip in annotation file

################################################
# Libraries

print("############################")
print("######     Step 14     #####")
print("############################")
print("# HLA imputation through Axiom HLA Analysis")
print("# Use AffyIDsforVCF_Conversion_MS.R to get file to rename the SNPs to affyID")
print("")
print("")



library("optparse")
library(stringr)
library(dplyr)
library(foreach)
library(doParallel)
library(data.table)


################################################
### definition of the inputs

option_list=list(
  make_option(c("-a","--annotation_table"),type="character", default = NULL, help="annot.csv file of the UFDIchip"),
  make_option(c("-b","--bim_file"),type="character", default = NULL, help="Bim file of the sex-concordant samples"),
  
  make_option(c("-o","--output_file_1"),type="character", default="renameBIMforvcf", help="Output file, rename BIM for vcf file"),
  make_option(c("-x","--skip_rows"), type="integer", help="Number of header rows in annotation table to skip"),
  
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


# set path to library file
libraryfile <- read.csv(file=opt$annotation_table, sep = ",", comment.char="#")[,c(1:3)]
#libraryfile <-read.csv(file="/orange/brusko/leobalzano/UFDIchip/APT/Axiom_UFDIchip.na36.r1.a1.annot.csv",sep = ",", skip = 20)[,c(1:3)]
#libraryfile <- read.csv("/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/Axiom_UFDIchip.na36.r1.a1.annot.csv", sep = ",", skip = 20)[,c(1:3)]
dim (libraryfile)
affyandrsids <- libraryfile[,1:3]

affyandrsids$format[affyandrsids$dbSNP.RS.ID == "---"] <- 
  affyandrsids$Affy.SNP.ID[affyandrsids$dbSNP.RS.ID == "---"]

affyandrsids$format[affyandrsids$dbSNP.RS.ID != "---"] <- 
  paste0(affyandrsids$Affy.SNP.ID,";",affyandrsids$dbSNP.RS.ID)[affyandrsids$dbSNP.RS.ID != "---"]

updatedidsandaffyidsonly <- affyandrsids[,c(4,2)]


bim <- read.table(opt$bim)
#bim <- read.table("/orange/brusko/leobalzano/UFDIchip/QC42_50_51/No_discordant_sex_samples.bim")
#bim <- read.table("/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/testwithghost.bim")

bimwithheaders <- setNames(bim, c("chr","format","V3","V4","V5","V6"))

renamelibrary <- inner_join(bimwithheaders, updatedidsandaffyidsonly, by="format")
renamelibraryfile <- renamelibrary[,c(2,7)]

#head(renamelibraryfile)
#renamelibraryfile[renamelibraryfile$format == "rs2187688",]

uniquerenamelibraryfile <- renamelibraryfile[!duplicated(renamelibraryfile$format), ] 
testeo<-uniquerenamelibraryfile
testeo<-testeo[!duplicated(testeo),]
print("dim(uniquerenamelibraryfile)")
print(dim(uniquerenamelibraryfile))
print("dim (testeo)")
print(dim(testeo))

#testeo[testeo$format == "Affx-6135496;rs2377037",]
#renamelibraryfile[renamelibraryfile$format == "Affx-10073594",]
#testeo[testeo$format == "Affx-10073594",]
#uniquerenamelibraryfile[uniquerenamelibraryfile$format == "Affx-6135496;rs2377037",]



#$#$#$#$#


print("#-------------------------#")
print("Saving the output file")
filename1=paste(opt$dir,"/",opt$output_file_1,".txt",sep='')
print("filename1")
print(filename1)
write.table(uniquerenamelibraryfile,file=filename1,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)

print("File successfully created and saved!")

# END
