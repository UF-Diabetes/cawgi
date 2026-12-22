################################################
######     HLA_three_main_genotypes.R     ######
################################################
# Author: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Created: July/01/2022
# Last update: July/01/2022

# This script is to calculate the HLA of the three main genotypes related to Type 1 Diabetes.


# This script is a new branch tha uses the results from step 18 of 
# QC processing of the UFDIchip data processing pipeline.

# It uses as input No_discordant_sex_samples_noduplicates.vcf files
# As output it generates the information required in a table.

################################################
# Libraries
library("optparse")
library(stringr)
library(dplyr)
library(foreach)
library(doParallel)
library(data.table)
library (vcfR)


################################################
### definition of the inputs

option_list=list(
  make_option(c("-v","--vcf_file"),type="character", default = NULL, help="vcf file with no discordat sex and without duplicate snps"),
  #make_option(c("-g","--fam_final"),type="character", default = NULL, help="Insert final fam file to be modified"),
  
  make_option(c("-s","--output_file_1"),type="character", default="HLA_DR_main_results", help="Output file 1 name. Sample ID's"),
  #make_option(c("-k","--output_file_2"),type="character", default="keep", help="Name of the file where only the plates in the batch report are kept"),
  #make_option(c("-r","--output_file_3"),type="character", default="controls_removed", help="Removing the controls from the file"),
  
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
  
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)
#opt=NULL
#filename="HLA_DR_main_results_Plates_39_40_41"
#opt$output_file_1<-filename
  
################################################
# Loading data
print("#-------------------------#")
print("Processing data, please wait...")

#thevcffile<-read.vcfR(file="/orange/brusko/leobalzano/UFDIchip/QC42_50_51/No_discordant_sex_samples_noduplicates.vcf")
#thevcffile<-read.vcfR(file="/orange/brusko/leobalzano/UFDIchip/QC52_53_54_55_56/AxiomGT1.calls_rsids_pids.vcf")

thevcffile <- read.vcfR(file = opt$vcf_file)
head(thevcffile)
dim (thevcffile)

thevcffile2<-data.frame (cbind(thevcffile@fix,thevcffile@gt), check.names = FALSE)
dim(thevcffile2)
thevcffile2[1:10,1:10]

vectorofsnps<-c("rs2187668", "rs3129889","rs7454108")

smallvcffile<-thevcffile2[thevcffile2[,3] %in% vectorofsnps,]
rm(thevcffile, thevcffile2)
dim(smallvcffile)
rownames(smallvcffile)<-smallvcffile[,3]
smallvcffile[,1:20]

smallvcffile2<-data.frame(t(smallvcffile[,c(10:ncol(smallvcffile))]))
smallvcffile2
losrownames<-gsub("^.*\\_","",rownames(smallvcffile2))
rownames(smallvcffile2)<-losrownames
smallvcffile2
table(smallvcffile2$rs3129889)
table(smallvcffile2$rs2187668)
table(smallvcffile2$rs7454108)
smallvcffile2$HLA_DR15<-ifelse(smallvcffile2$rs3129889 == "0/0" | is.na(smallvcffile2$rs3129889),0,
                     ifelse(smallvcffile2$rs3129889 == "0/1","DR15/X","DR15/15"))

smallvcffile2$HLA_DR3<-ifelse(smallvcffile2$rs2187668 == "0/0"| is.na(smallvcffile2$rs2187668),0,
                     ifelse(smallvcffile2$rs2187668 == "0/1","DR3/X","DR3/3"))
smallvcffile2$HLA_DR4<-ifelse(smallvcffile2$rs7454108 == "0/0"| is.na(smallvcffile2$rs7454108),0,
                     ifelse(smallvcffile2$rs7454108 == "0/1","DR4/X","DR4/4"))


smallvcffile2$alltogether<-paste(smallvcffile2$HLA_DR15,smallvcffile2$HLA_DR3,smallvcffile2$HLA_DR4,sep="_")

print("THE FOLLOWING TABLE IS VERY IMPORTANT")
print("table (smallvcffile2$alltogether)")

print(table (smallvcffile2$alltogether))



smallvcffile2$HLA_DR<-ifelse (smallvcffile2$alltogether == "0_0_0", "DRX/X",
        ifelse (smallvcffile2$alltogether == "0_0_DR4/4","DR4/4",
                ifelse (smallvcffile2$alltogether == "0_0_DR4/X","DR4/X",
                        ifelse (smallvcffile2$alltogether == "0_DR3/3_0","DR3/3",
                                ifelse (smallvcffile2$alltogether == "0_DR3/X_0","DR3/X",
                                        ifelse (smallvcffile2$alltogether == "DR15/15_0_0","DR15/15",
                                                ifelse (smallvcffile2$alltogether == "DR15/X_0_0","DR15/X",
                                                        
                                                        ifelse (smallvcffile2$alltogether == "0_DR3/X_DR4/X","DR3/4",
                                                                ifelse (smallvcffile2$alltogether == "DR15/X_0_DR4/X","DR4/15",
                                                                        ifelse (smallvcffile2$alltogether == "DR15/X_0_DR4/4","DR4/4/15*",
                                                                                ifelse (smallvcffile2$alltogether == "DR15/X_0_DR4/X","DR4/15",
                                                                                        ifelse (smallvcffile2$alltogether == "DR15/X_DR3/X_0","DR3/15",paste0(smallvcffile2$alltogether,"*") )
                                                                                )
                                                                        )
                                                                )
                                                        )
                                                )
                                        )
                                )
                        )
                )
        )
)
                                                                                                
smallvcffile2<-smallvcffile2[,-which(names(smallvcffile2) %in% c("alltogether"))]                              
smallvcffile2
print(table(smallvcffile2$HLA_DR))

# 


print("#-------------------------#")
print("Saving the output files")
filename1=paste(opt$dir,"/",opt$output_file_1,".txt",sep='')
print("filename1")
print(filename1)



write.table(smallvcffile2,file=filename1,sep="\t",row.names=TRUE, col.names=TRUE,
            quote = FALSE)

print("HLA_DR main genotypes successfully calculated!")
print("File successfully created and saved!")

# END
