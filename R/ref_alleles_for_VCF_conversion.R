################################################
###     RefAllelesforVCFconversion_MRS.R     ###
################################################
# Authors: Melanie Shapiro, Leandro Balzano-Nogueira
# mshapir@ufl.edu, leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Last update: Apr/08/2022

# This script is to get file for reference alleles.

# This script is for step 19 of QC processing of the UFDIchip data processing pipeline.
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
print("######     Step 16     #####")
print("############################")
print("# HLA imputation through Axiom HLA Analysis")
print("# Use RefAllelesforVCFconversion_MRS.R to get file for ref alleles")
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
  
  make_option(c("-o","--output_file"),type="character", default="refallelesforvcfconversion", help="Output file, reference alleles for vcf conversion"),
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
libraryfile <- read.csv(file=opt$annotation_table, sep = ",", comment.char="#")[,c(2,14)]
#libraryfile <- read.csv("/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/Axiom_UFDIchip.na36.r1.a1.annot.csv", sep = ",", skip = 20)[,c(2,14)]
dim (libraryfile)

affyandrefallele <- libraryfile

# remove duplicate SNP IDs
uniqueSNPs <- affyandrefallele[!duplicated(affyandrefallele$Affy.SNP.ID), ] 

print("dim(uniqueSNPs)")
print(dim(uniqueSNPs))


print("#-------------------------#")
print("Saving the output file")
filename1=paste(opt$dir,"/",opt$output_file,".txt",sep='')
print("filename1")
print(filename1)
write.table(uniqueSNPs,file=filename1,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)

print("File successfully created and saved!")

# END
