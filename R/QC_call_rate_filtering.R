################################################
#####     QC_CallRate_filtering_HPG2.R     #####
################################################
# Author: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Last update: Mar/18/2022

# This script is to perform the QC call rate filtering of AxiomGT1.report.txt
# We are using the default threshold of "remove samples < 97%.

# This script is for step 4 of QC processing of the UFDIchip data processing pipeline.
################################################
# UPDATE
# Author: Jeremy R B Newman
# jrbnewman@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Last update: May/14/2025

# Updated to read in the QC report/design file used later in case plateIDs are
# not readily parseable from filenames


################################################
# Libraries

print("############################")
print("######     Step 4     ######")
print("############################")
print("# QC call rate filtering")
print("")
print("")

library("optparse")
library(stringr)
library(foreach)
library(doParallel)


################################################
### definition of the inputs

option_list=list(
  make_option(c("-t","--table_qc"),type="character", default = NULL, help="QC table output file"),
  make_option(c("-r","--report_GT1"),type="character", default = NULL, help="Report GT1 file"),
  make_option(c("-c","--CEL_files2"),type="character", default = NULL, help="list of the CEL files subsetted previously"),
  make_option(c("-q","--batch_report"),type="character", default = NULL, help="Batch report/design file relating sample to plate"),

  #make_option(c("-n","--name"), type="character",default = "output", help="Insert the name you want your output to have "),
  make_option(c("-o","--output_file"),type="character", default="QC_cel_files3", help="Output file name"),
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


####

#opt <- list()
#opt$table_qc <- "/orange/brusko/jrbnewman/genotyping/UFDIchip_pipeline_test/out_PipelineTest/QC_out_PipelineTest.txt"
#opt$report_GT1 <- "/orange/brusko/jrbnewman/genotyping/UFDIchip_pipeline_test/out_PipelineTest/step1/AxiomGT1.report.txt"
#opt$CEL_files2 <- "/orange/brusko/jrbnewman/genotyping/UFDIchip_pipeline_test/out_PipelineTest/QC_cel_files2.txt"
#opt$dir <- "/orange/brusko/jrbnewman/genotyping/UFDIchip_pipeline_test/out_PipelineTest"
#opt$batch_report <- "/orange/brusko/jrbnewman/genotyping/UFDIchip_pipeline_test/test_batch_report.txt" 

print("opt")
print (opt)

################################################
# Loading data
print("#-------------------------#")
print("Loading data")
#qctesteo2 <- read.delim(file="/orange/brusko/leobalzano/UFDIchip/QC62_63_64_65/qcplates62_63_64_65.txt", comment.char="#")
#qctesteo2 <- read.delim(file="/orange/brusko/leobalzano/UFDIchip/QC66_67_68/qcplates66_67_68.txt", comment.char="#")
#qcCelfiles2 <- read.delim(file="/orange/brusko/leobalzano/UFDIchip/QC62_63_64_65/QC_cel_files2.txt")
#AxiomReportGT1 <- read.table(file="/orange/brusko/leobalzano/UFDIchip/QC62_63_64_65/step1/AxiomGT1.report.txt", header=TRUE, quote="\"" )

qctesteo2 <- read.delim(file=opt$table_qc, comment.char="#")
print(head(qctesteo2))

batchreport <- read.delim(file=opt$batch_report)
print(head(batchreport))


qcCelfiles2 <- read.delim(file=opt$CEL_files2)
print(head(qcCelfiles2))

AxiomReportGT1 <- read.table(file=opt$report_GT1, header=TRUE, quote="\"" )
print(head(AxiomReportGT1))

print("#-------------------------#")
print("Analyzing the data")
#print("Playing...")

cel2plate <- batchreport[,c("Plate","Data_File")]
names(cel2plate) <- c("plate","cel_files")
cel2plate$plate <- paste0("P",cel2plate$plate)

qctesteo2andplates <- merge(x=qctesteo2, y=cel2plate, by="cel_files", all.x=TRUE)
filesandplates <- merge(x=qcCelfiles2, y=cel2plate, by="cel_files", all.x=TRUE)
AxiomReportGT1andplates <- merge(x=AxiomReportGT1, y=cel2plate, by="cel_files", all.x=TRUE)


# Now, let's subset the data

AxiomReportGT1_subset<-AxiomReportGT1andplates[AxiomReportGT1andplates[,"call_rate"] > 97,]
print(head(AxiomReportGT1_subset))

#qcCelfiles2
thefiles<-gsub(".*/(.*)", "\\1", qcCelfiles2$cel_files)

theselectedfiles<-data.frame(qcCelfiles2[thefiles %in% AxiomReportGT1_subset[,1],])
colnames(theselectedfiles)<-colnames(qcCelfiles2)
print(head(theselectedfiles))
str(theselectedfiles)
QC_cel_files3<-theselectedfiles


# write.table(QC_cel_files3, "QC_cel_files2.txt", row.names = FALSE)

print("#-------------------------#")
print("Step 5 QC the plates")
print("Calculating plate pass rate")


vecplates<-unique(qctesteo2andplates$plate)
platepassrate<-averageQCcallrate<-platesevaluated<-NULL
for (i in 1:length(vecplates) ) {
  plateinuse<-vecplates[i]
  allsamplestab<-qctesteo2andplates[qctesteo2andplates$plate == plateinuse,]
  Axiomtabelita<-AxiomReportGT1_subset[AxiomReportGT1_subset$plate == plateinuse,]
  
  preplatepassrate<- (nrow(Axiomtabelita) *100) / nrow (allsamplestab)
  platepassrate<-c(platepassrate,preplatepassrate)
  preaverageQCcallrate<-mean(Axiomtabelita$call_rate)
  averageQCcallrate<-c(averageQCcallrate,preaverageQCcallrate)
  platesevaluated<-c(platesevaluated,plateinuse)
}
finalTab<-data.frame(cbind(Plate=platesevaluated,Plate_Pass_Rate=platepassrate,AverageQCcallrate=averageQCcallrate) )

print("#-------------------------#")
print ("Plate pass rate table")
print (finalTab)


# If non-passing plates are identified in step 6, then all samples from these plates must also be 
# removed in the process of creating cel_list3.txt

# Note: Plates with average QC call rate <98.5% are of low quality and can result in lower
# genotyping performance of samples on plates with high average QC call rates. Samples on
# such plates should be removed from the final genotyping run and considered for reprocessing

print("#-------------------------#")
print("Evaluating the average QC call rate per plate")

QC_cel_files3
thefilesin3<-gsub(".*/(.*)", "\\1", QC_cel_files3$cel_files)
##
lst<-strsplit (thefilesin3,split = "_")
prethefilesin3<-newthefilesin3<-NULL
for (ni in 1:length(lst) ) {
  
  x<-lst[ni][[1]][[3]]
  if (toupper(substr(x, 1, 1)) == "P" ) {
    prethefilesin3<-thefilesin3[ni]
    newthefilesin3<-c(newthefilesin3,prethefilesin3)
  } else {
    prethefilesin3<-paste0("1_",thefilesin3[ni])
    newthefilesin3<-c(newthefilesin3,prethefilesin3)
  }
}
newthefilesin3
thefilesin3<-newthefilesin3
##
thefilesin3<- gsub("Plate", "P0", thefilesin3)
theplates<-gsub("(.*_){2}(P\\d+)_.+", "\\2", thefilesin3);theplates
QC_cel_files3andplates<-cbind (QC_cel_files3,plate=theplates)

platestoberemoved<-NULL
for (ii in 1:nrow(finalTab)){
  if (as.numeric(as.character(finalTab$AverageQCcallrate[ii]))< 98.5) {
    preplatetoberemoved<- finalTab$Plate[ii]
    print(paste(preplatetoberemoved, "needs to be removed"))
    platestoberemoved<-c(platestoberemoved,preplatetoberemoved)
  } else { }
  
}
if (is.null(platestoberemoved)) {
  print("No plates were removed" )
  QC_cel_files3_Final<-QC_cel_files3
} else {
  print(paste(c("All samples from plate(s)",platestoberemoved, "were removed"),collapse = " " ) )
  prefiles3<-QC_cel_files3andplates [!QC_cel_files3andplates$plate %in% platestoberemoved,];prefiles3
  QC_cel_files3_Final<-QC_cel_files3[QC_cel_files3$cel_files %in% prefiles3$cel_files,,drop=FALSE]
}


print ("QC_cel_files3")
print (QC_cel_files3)

print("#-------------------------#")
print("Saving the new CEL list")
filename=paste(opt$dir,"/",opt$output_file,".txt",sep='')
print("filename")
print(filename)


write.table(QC_cel_files3_Final, file = filename, row.names = FALSE, quote = FALSE)

print("CEL list successfully subsetted!")
