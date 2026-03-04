################################################
##     Case_id_vs_SNP_Alleles_generator.R     ##
################################################
# Author: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Created: August/07/2024
# Last update: August/07/2024

# This script is to generate a table of case_id vs SNPs with the reference and alternative alleles separated by a space.
#Something like this:
# case_id	rs6679677	rs3024505	rs2111485
#    1000	      A C	      G G	      G G
#    1002	      C C	      G G	      G G
#    1003	      C C	      G G	      A A

# This will be step 8 of GRS2Calculation_QCXX_to_YY.sbatch

# It uses as input TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic.vcf files
# As output it generates the information required in a txt file.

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
  #make_option(c("-r","--referenceSNPsversionR3"),type="character", default = NULL, help="Insert the SNPs to calculate GRS2"),
  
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

#thevcffile<-read.vcfR(file="/orange/brusko/UFDIchip/pipeline_2.0/GRSs/results/QC39_to_86/GRS2/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic.vcf")
#themodel <- read.table(file="/orange/brusko/UFDIchip/pipeline_2.0/GRSs/data/GRS2_model_forTOPMed_versionR3.txt", header= TRUE)

thevcffile <- read.vcfR(file = opt$vcf_file)
head(thevcffile)
dim (thevcffile)

thevcffile2<-data.frame (cbind(thevcffile@fix,thevcffile@gt), check.names = FALSE)
dim(thevcffile2)
thevcffile2[1:10,1:10]

# themodel <- read.table(file=opt$referenceSNPsversionR3, header= TRUE)
# print(head(themodel))
# dim(themodel)




# Removing unnecessary columns:
thevcffile2<- thevcffile2[,c(3,4,5,10:ncol (thevcffile2))]
thevcffile2[,1:10]

# Format the sample names
loscolnames<-gsub("^.*\\_","",colnames(thevcffile2))
colnames(thevcffile2)<-loscolnames
thevcffile2[1:10,1:10]
rownames(thevcffile2)<- thevcffile2[,1]

# Removing the allele that is not useful for GRS2 calculation rs1272765633
dim (thevcffile2)
thevcffile2<-thevcffile2[!(rownames (thevcffile2) == "rs1272765633"),]
dim(thevcffile2)

# Transforming from numbers to allele nucleotides
#dat<-thevcffile2[1:10,1:10] # test
dat<-thevcffile2

dat2 <- dat [,-c(1:3)]
for (i in 1: nrow (dat2)) {
  
  theref<-dat[i,2]
  thealt<-dat[i,3]
  dat2[i,]<-ifelse (dat2[i,] == "0/0", paste (theref,theref, sep = " "),
          ifelse (dat2[i,] == "0/1", paste (theref,thealt, sep = " "),paste (thealt,thealt, sep = " ")))
  #print(paste("end of round", i))
  #print(dat2)
}
dat2[1:10,1:10]

dat3<-t(dat2)
dat3<- data.frame(case_id = rownames(dat3),dat3)
rownames(dat3)<- seq (1:nrow(dat3))

if (ncol (dat3) <10) {
  dat3[1:10,1:ncol(dat3)]
} else {
  dat3[1:10,1:10]  
}
#colnames(dat3)
# 

print("#-------------------------#")
print("Saving the output files")
filename1=paste(opt$dir,"/",opt$output_file_1,".txt",sep='')
print("filename1")
print(filename1)



write.table(dat3,file=filename1,sep="\t",row.names=TRUE, col.names=TRUE,
            quote = FALSE)

print("Case Id vs SNP alleles successfully created and saved!")

# END
