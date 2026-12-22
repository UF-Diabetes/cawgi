################################################
############     AddrsIDs_MRS.R     ############
################################################
# Authors: Melanie Shapiro, Leandro Balzano-Nogueira
# mshapir@ufl.edu, leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Last update: Mar/24/2022

# This script is to replace AFFX with Affyid;rsid

# This script is for step 8 of QC processing of the UFDIchip data processing pipeline.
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
print("######     Step 9     ######")
print("############################")
print("# Using AddrsIDs_MRS.R to replace AFFX with Affyid;rsid")
print("")
print("")


library("optparse")
library(stringr)
library(dplyr)
library(foreach)
library(doParallel)


################################################
### definition of the inputs

option_list=list(
  make_option(c("-a","--annotation_table"),type="character", default = NULL, help="annot.csv file of the UFDIchip"),
  make_option(c("-m","--map"),type="character", default = NULL, help="Map of the calls"),
  make_option(c("-o","--output_file"),type="character", default="RenameMAP", help="Output file name"),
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


# "/Users/leobalzano/Dropbox\ \(UFL\)/Diabetes2022/UFDIchip2022/datasets/Axiom_UFDIchip.na36.r1.a1.annot.csv"
# "/Users/leobalzano/Dropbox\ \(UFL\)/Diabetes2022/UFDIchip2022/datasets/AxiomGT1.calls.map"
# setwd("C:/Users/dboone/Desktop/Library Files/Hg38/Axiom_UFDIchip.na36.r1.a1.annot.csv")

# set path to library file
libraryfile <- read.csv(file=opt$annotation_table, sep = ",", comment.char="#")
#libraryfile <- read.csv("/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/Axiom_UFDIchip.na36.r1.a1.annot.csv", sep = ",", skip = 20)

# formatting library file for matching to map
affyandrsids <- libraryfile[,1:3]

affyandrsids$format[affyandrsids$dbSNP.RS.ID == "---"] <- 
  affyandrsids$Affy.SNP.ID[affyandrsids$dbSNP.RS.ID == "---"]

affyandrsids$format[affyandrsids$dbSNP.RS.ID != "---"] <- 
  paste0(affyandrsids$Affy.SNP.ID,";",affyandrsids$dbSNP.RS.ID)[affyandrsids$dbSNP.RS.ID != "---"]

affyandrsidsonly <- affyandrsids[,c(1,4)]

# set path to map, match probe names to affy and rsids, export text file for renaming
map <- read.table(opt$map)
#map <- read.table("/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/AxiomGT1.calls.map")
mapwithheaders <- setNames(map, c("chr","Probe.Set.ID","V3","pos"))

renamelibrary <- inner_join(mapwithheaders, affyandrsidsonly, by="Probe.Set.ID")
renamelibraryfile <- renamelibrary[,c(2,5)]

print("#-------------------------#")
print("Saving the file to rename the map")
filename=paste(opt$dir,"/",opt$output_file,".txt",sep='')
print("filename")
print(filename)

write.table(renamelibraryfile,file=filename,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)


print("File to rename the map successfully subsetted!")

# END
