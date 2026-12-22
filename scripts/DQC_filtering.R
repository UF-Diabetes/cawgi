################################################
#########     DQC_filtering_HPG2.R     #########
################################################
# Author: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Last update: Mar/17/2022

# This script is to perform the filtering of CEL files using the default DQC threshold of 0.82.

# This script is for step 2 of QC processing of the UFDIchip data processing pipeline.

################################################
print("############################")
print("######     Step 2     ######")
print("############################")
print("# DQC filtering")
print("")
print("")

# Libraries
library("optparse")

################################################
### definition of the inputs
option_list=list(
  make_option(c("-t","--table_qc"),type="character", default = NULL, help="QC table output file"),
  make_option(c("-c","--CEL_files"),type="character", default = NULL, help="Original list of the CEL files"),
  
  #make_option(c("-n","--name"), type="character",default = "output", help="Insert the name you want your output to have "),
  make_option(c("-o","--output_file"),type="character", default="QC_cel_files2", help="Output file name"),
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
  
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)

################################################
# Loading data
print("#-------------------------#")
print("Loading data")
qcCelfiles <- read.delim(file=opt$CEL_files)
print(head(qcCelfiles))

qctesteo2 <- read.delim(file=opt$table_qc, comment.char="#")
print(head(qctesteo2))

print("#-------------------------#")
#print("Playing...")
print("Analyzing the data")

#qctesteo2<- rbind(qctesteo2,qctesteo2[nrow(qctesteo2),])
#print("dim(qctesteo2)")
#print(dim(qctesteo2))
#qctesteo2$axiom_dishqc_DQC<-c(qctesteo2$axiom_dishqc_DQC[1:(length(qctesteo2$axiom_dishqc_DQC)-1)],0.8)
print("dim(qctesteo2)")
print(dim(qctesteo2))
print("qctesteo2")
print(qctesteo2)


#str(qcCelfiles)
#print("dim(qcCelfiles)")
#print(dim(qcCelfiles))
#print("qcCelfiles")
#print(qcCelfiles)

#qcCelfiles<-rbind(qcCelfiles,"/orange/brusko/melanie/Affy\\ Processing/testing/UFDI_Plate50-53/culete.CEL")

print("dim(qcCelfiles)")
print(dim(qcCelfiles))
print("qcCelfiles")
print(qcCelfiles)


# Now, let's subset the data

qctesteo2_subset<-qctesteo2[qctesteo2[,"axiom_dishqc_DQC"] > 0.82,]
qctesteo2_subset

qcCelfiles
thefiles<-gsub(".*/(.*)", "\\1", qcCelfiles$cel_files)

theselectedfiles<-data.frame(qcCelfiles[thefiles %in% qctesteo2_subset[,1],])
colnames(theselectedfiles)<-colnames(qcCelfiles)
theselectedfiles
str(theselectedfiles)
QC_cel_files2<-theselectedfiles

print ("QC_cel_files2")
print (QC_cel_files2)

print("#-------------------------#")
print("Saving the new CEL list")
filename=paste(opt$dir,"/",opt$output_file,".txt",sep='')
print("filename")
print(filename)

write.table(QC_cel_files2, file = filename, row.names = FALSE, quote = FALSE)
#write.table(QC_cel_files2, file = filename, row.names = FALSE)


print("CEL list successfully subsetted!")
################################################
# Coding in Local:
# Data:
# qcCelfiles <- read.delim("~/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/QC_cel_files.txt")
# qcCelfiles
# 
# qctesteo2 <- read.delim("~/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/qctesteo2.txt", comment.char="#")
# qctesteo2
# dim(qctesteo2)
# # test to remove a row: for this I will add a row changing the DQC value so it is removed after processing.
# #axiom_dishqc_DQC
# qctesteo2<- rbind(qctesteo2,qctesteo2[nrow(qctesteo2),])
# dim(qctesteo2)
# qctesteo2$axiom_dishqc_DQC<-c(qctesteo2$axiom_dishqc_DQC[1:(length(qctesteo2$axiom_dishqc_DQC)-1)],0.8)
# qctesteo2
# 
# str(qcCelfiles)
# qcCelfiles<-rbind(qcCelfiles,"/orange/brusko/melanie/Affy\\ Processing/testing/UFDI_Plate50-53/culete.CEL")
# 
# 
# # Now, let's subset the data
# 
# qctesteo2_subset<-qctesteo2[qctesteo2[,"axiom_dishqc_DQC"] > 0.82,]
# qctesteo2_subset
# 
# qcCelfiles
# thefiles<-gsub(".*/(.*)", "\\1", qcCelfiles$cel_files)
# 
# theselectedfiles<-data.frame(qcCelfiles[thefiles %in% qctesteo2_subset[,1],])
# colnames(theselectedfiles)<-colnames(qcCelfiles)
# theselectedfiles
# str(theselectedfiles)
# QC_cel_files2<-theselectedfiles
# 
# 
# write.table(QC_cel_files2, "QC_cel_files2.txt", row.names = FALSE)

#















