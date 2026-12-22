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

print("############################")
print("######     Step 13     #####")
print("############################")
print("Bypass")
print("# Transform No_discordant_sex_samples_noduplicates to rsIDs only")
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
  make_option(c("-r","--reference_file"),type="character", default = NULL, help="reference bim file of the study"),
  make_option(c("-s","--study_file"),type="character", default = NULL, help="study bim file"),
  #make_option(c("-m","--map"),type="character", default = NULL, help="Map of the calls"),
  make_option(c("-o","--output_file"),type="character", default="SNPs_toRetain", help="Output file name"),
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

referencefile <- read.delim(file=opt$reference_file, header=F)
#referencefile <- read.delim("/orange/brusko/UFDIchip/1000Gen/plink1/all_phase3.bim", header = F)
#referencefile <- read.delim("/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/all_phase3.bim", header = F)
#referencefile <- read.table("/orange/brusko/leobalzano/UFDIchip/Admixture/src/all_hg38.bim"[-9884381])
#dim(referencefile)
#head(referencefile)

####
studyfile <- read.delim(file=opt$study_file, header=F)
#studyfile <- read.delim("/orange/brusko/leobalzano/UFDIchip/QC42_50_51//No_discordant_sex_samples_noduplicates.bim", header = F)
#studyfile <- read.delim("/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/testwithghost.bim", header = F)

#dim(studyfile)
#head(studyfile)
#opt<-NULL
#opt$study_file<-"/orange/brusko/leobalzano/UFDIchip/QC42_50_51/No_discordant_sex_samples_noduplicates.bim"
namestudy<-gsub(".*/(.+).bim", "\\1", opt$study_file)
completenamestudy<-paste0(namestudy,".bim")
pathstudy<-gsub(completenamestudy, "\\1", opt$study_file)

if (length(grep(";",studyfile$V2)) >0 ) {
  print(paste("Since the study file contains the names in the format Affx;rsID, These names will be transformed to rsID only, saving a copy of the original study file."))
  stdf<-studyfile
  
  print("#-------------------------#")
  print("Saving the original study file")
  filenameOriginal=paste(pathstudy,"Original_",completenamestudy,sep='')
  print("Original filename")
  print(filenameOriginal)
  
  write.table(stdf,file=filenameOriginal,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)
  
  
  pc<-studyfile$V2
  pc2<-strsplit(as.character(pc),split = ";")
  
  
  
  studyfile$V2_2<-sapply(pc2, "[", 2 )
  studyfile$V2_2<-ifelse(is.na(studyfile$V2_2),studyfile$V2,studyfile$V2_2)
  #print(anyNA(studyfile$V2_2))
  
  
  print("#-------------------------#")
  print("Saving the lists of SNPs to be retained. Multiallelic SNPs were removed")
  
  studfileNoDup<-studyfile[! studyfile$V2 %in% unique(studyfile[duplicated(studyfile$V2), "V2"]), ]
  print("table (table(studfileNoDup$V2))")
  table (table(studfileNoDup$V2))
  
  length(unique(studyfile$V2))
  length(unique(studfileNoDup$V2))
  head (studfileNoDup)
  
  dim(studyfile);dim(studfileNoDup)
  print(paste(dim(studyfile)[1] - dim(studfileNoDup)[1],"duplicated rows were removed from the SNP list"))
  
  theSNPs<-intersect(studfileNoDup$V2_2,referencefile$V2)
  length(theSNPs)
  table (table(theSNPs))
  table (table(studyfile$V2))
  
  print(paste(length(theSNPs),"loci found in both SNP array sets."))
  
  
  
  theSNPswithAffy<- studfileNoDup$V2[studfileNoDup$V2_2 %in% referencefile$V2 ]
  length(theSNPswithAffy)
  
  studyfile$V2<-studyfile$V2_2
  studyfile<-studyfile[,1:6]
  
  # #### New study:
  # # head(studyfile)
  # head(referencefile)
  # # Step to convert the zeros of study extract into the corresponding reference letter.
  # vectorIDswithzeros<- studyfile[studyfile$V5 ==0 | studyfile$V6 == 0,]
  # nrow(vectorIDswithzeros)
  # print(paste("There are",nrow(vectorIDswithzeros),"SNPs with a zero in least one of both reference or alternative alleles. These zeros will be converted to the corresponding reference nucleotide."))
  # 
  # reffile<-referencefile[referencefile$V2 %in% ]
  # #studyfile$V5
  # test<-studyfile
  # test$V7<-ifelse(studyfile$V5 == 0, referencefile$V5[referencefile$V2 ==studyfile$V2 ],studyfile$V5)
  # dim(studyfile);dim(test)
  # 
  # 
  # #studyfile$V6<-ifelse(studyfile$V6 == 0, referencefile$V6[studyfile$V2 ==referencefile$V2 ],studyfile$V6)
  # 
  # # Alleles A1 and A2 must be different, so I will add the following:
  # errores<-studyfile[studyfile$V5 == studyfile$V6,]
  # print(paste("There are",nrow(errores),"SNPs with Identical A1 and A2 alleles. These alleles will be converted to the corresponding reference nucleotide."))
  # 
  # studfile3$V5<-ifelse(studfile3$V5 == studfile3$V6, reffile$V5[studfile3$V2 ==reffile$V2 ],studfile3$V5)
  # studfile3$V6<-ifelse(studfile3$V5 == studfile3$V6, reffile$V6[studfile3$V2 ==reffile$V2 ],studfile3$V6)
  # 
  # print("Some identical alleles")
  # print(head(errores))
  # 
  # print("Those SNPs with identical alleles fixed")
  # print(head(studfile3[ studfile3$V2 %in% head(errores$V2),]))
  # 
  
  
  
  
  # studfile2<-studfile[!duplicated (studfile),]
  # 
  # dim(studfile);dim(studfile2)
  # print(paste(dim(studfile)[1] - dim(studfile2)[1],"duplicated rows were removed from study_extract"))
  # 
  # studyfile[!duplicated (studyfile),]
  
  ###
  
  
  print("#-------------------------#")
  print("Saving the SNPs set")
  filename=paste(opt$dir,"/",opt$output_file,".txt",sep='')
  print("filename")
  print(filename)
  
  write.table(theSNPs,file=filename,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)
  
  print("#-------------------------#")
  print("Saving the SNPs set with Affx name")
  filenamewithaffy=paste(opt$dir,"/",opt$output_file,"_withAffy.txt",sep='')
  print("filenamewithaffy")
  print(filenamewithaffy)
  
  write.table(theSNPswithAffy,file=filenamewithaffy,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)
  
  
  print("#-------------------------#")
  print("Saving the new study name")
  filenamenewBim=paste(pathstudy,completenamestudy,sep='')
  print("filenamenewBim")
  print(filenamenewBim)
  #studyfile<-studyfile[match(theSNPs, studyfile$V2),]
  
  write.table(studyfile,file=filenamenewBim,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)
} else {
  print(paste("Since the study file contains the names in the format rsID, No transformation was performed."))
  
  print("#-------------------------#")
  print("Saving the lists of SNPs to be retained. Multiallelic SNPs were removed")
  
  
  studfileNoDup<-studyfile[! studyfile$V2 %in% unique(studyfile[duplicated(studyfile$V2), "V2"]), ]
  print("table (table(studfileNoDup$V2))")
  table (table(studfileNoDup$V2))
  
  length(unique(studyfile$V2))
  length(unique(studfileNoDup$V2))
  
  dim(studyfile);dim(studfileNoDup)
  print(paste(dim(studyfile)[1] - dim(studfileNoDup)[1],"duplicated rows were removed from the SNP list"))
  
  theSNPs<-intersect(studfileNoDup$V2,referencefile$V2)
  length(theSNPs)
  #table (table(theSNPs))
  #table (table(studyfile$V2))
  
  print(paste(length(theSNPs),"loci found in both SNP array sets."))
  
  
  print("#-------------------------#")
  print("Saving the SNPs set")
  filename=paste(opt$dir,"/",opt$output_file,".txt",sep='')
  print("filename")
  print(filename)
  
  write.table(theSNPs,file=filename,sep="\t",row.names=FALSE, col.names=FALSE, quote = FALSE)
}

print("SNPs set successfully saved!")

# END
#filename<-"/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/SNPs_toRetain.txt"













