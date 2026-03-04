################################################
##############     AddPIDs.R     ###############
################################################
# Author: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Last update: May/16/2024

# This script is to replace CEL file names with UFDI PIDs and to make a list of 
# control wells and failed wells to remove from plink files

# This script is for step 12 of QC processing of the UFDIchip data processing pipeline.
# It is different from the previous versions since now It just uploads a txt file instead of the PED, reducing computing resources and time.

################################################
# Libraries

print("############################")
print("######     Step 12     #####")
print("############################")
print("# Use AddPIDs.R to replace CEL file names with UFDI PIDs and to make")
print("# a list of control wells and failed wells to remove from plink files")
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
  make_option(c("-b","--batch_report"),type="character", default = NULL, help="Batch report of the data studied"),
  make_option(c("-p","--ped_file"),type="character", default = NULL, help="ped_file of the chip"),
  
  make_option(c("-s","--output_file_1"),type="character", default="sampleIDs", help="Output file 1 name. Sample ID's"),
  make_option(c("-k","--output_file_2"),type="character", default="keep", help="Name of the file where only the plates in the batch report are kept"),
  make_option(c("-r","--output_file_3"),type="character", default="controls_removed", help="Removing the controls from the file"),
  
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
  
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)

################################################
# Loading data
print ("setting 125GB of usage memory")
system("ulimit -v 125000000")


print("#-------------------------#")
print("Processing data, please wait...")

#PAVPAVPAVPAV

#batchreport <- read.table("/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/UFDIchip_batch_report_20201015-2024.tsv", sep = "\t", header = TRUE)
#batchreport <- read.table("/orange/brusko/leobalzano/UFDIchip/QC/UFDIchip_batch_report_20201015-2024.tsv", sep = "\t", header = TRUE)
#batchreport <- read.table("/orange/brusko/leobalzano/UFDIchip/QC/UFDIchip_batch_report_2022Jul07.tsv", sep = "\t", header = TRUE)
#batchreport <- read.table("/orange/brusko/UFDIchip/pipeline_2.0/QC/UFDIchip_batch_report_2024May13.txt", sep = "\t", header = TRUE)

#batchreport[batchreport$Position == "A03",] #6188_UFDIchip_P081_A03.CEL is here

batchreport <- read.table(file=opt$batch_report, sep = "\t", header = TRUE)
print ("Batchreport was uploaded successfully")

#class(batchreport)
# fix the CEL file names with the spaces in the ped file (delete the spaces)

#pedfile <- data.frame(fread("/orange/brusko/UFDIchip/pipeline_2.0/QC39_to_86/step2/AxiomGT1.calls_recommended.ped", sep = "\t", select = c(1:2),header = FALSE))
#pedfile <- read.delim("/orange/brusko/UFDIchip/pipeline_2.0/QC39_to_86/step2/AxiomGT1.calls_recommendedcols1and2.txt", sep = "\t",header = FALSE)

pedfile <- read.delim(opt$ped_file, sep = "\t", header = F)
print ("ped file was uploaded successfully")

print ("dim (pedfile)")
dim (pedfile)
head (pedfile, n=20)
class(pedfile)
tabtab<-data.frame(t(t(table(batchreport$Data_File %in% pedfile[,1]))))
tabtab

#dim(tabtab)

print ("nrow of pedfile has to be equal to the number of samples present in the batch report (column TRUE)")

if (nrow(pedfile) ==  tabtab$Freq[tabtab$Var1 == "TRUE"] ) {
	print("All pedfiles are present in the batch report file, the procedure can be continued")
} else {
	print("Some pedfiles are absent from the batch report file, the procedure must be evaluated!")
}

#length(tabtab[tabtab == "TRUE"])

tabtab<-table(batchreport$Data_File %in% pedfile[,1])
if (dim(tabtab)>1){
  batchreport[batchreport$Data_File %in% pedfile[,1],]
  
  
  #pedfile$ <- gsub(" ", "",pedfile$)
  
  #data1$c <- gsub('_', '-', data1$c)
  
  
  # filter out control samples and missing data files
  batchreportrealsamples <- batchreport[tolower(batchreport$DNA_Label) != "control", ]
  dim(batchreportrealsamples)
  batchreportrealsampleswithdata <- batchreportrealsamples[batchreportrealsamples$Data_File != "", ]
  dim(batchreportrealsampleswithdata)
  batchreportrealsampleswithdata[batchreportrealsampleswithdata$UFDI_Label == "",]
  
  batchreportrealsampleswithdata$UFDI_Label[batchreportrealsampleswithdata$UFDI_Label == ""] <- 
    batchreportrealsampleswithdata$DNA_Label[batchreportrealsampleswithdata$UFDI_Label == ""]
  
  # remove duplicate samples per person
  #batchreportrealsampleswithdata[duplicated(batchreportrealsampleswithdata$UFDI_Label),]
  #batchreportrealsampleswithdata[batchreportrealsampleswithdata$UFDI_Label == 2051,]
  
  #batchreportrealsampleswithdata[c(757:777),]
  #uniquesamples <- batchreportrealsampleswithdata[!duplicated(batchreportrealsampleswithdata$UFDI_Label), ] 
  #uniquesamples[uniquesamples$UFDI_Label == "6188",]
  uniquesamples <- batchreportrealsampleswithdata
  #uniquesamples[uniquesamples$UFDI_Label == "6188",]
  dim(uniquesamples)
  # uniquesamples2 <- batchreportrealsampleswithdata[!duplicated(batchreportrealsampleswithdata$UFDI_Label), ] 
  # dim(uniquesamples2)
  # 
  print("#-------------------------#")
  print("Saving the output files")
  filename1=paste(opt$dir,"/",opt$output_file_1,".txt",sep='')
  print("filename1")
  print(filename1)
  
  
  sampleIDs <- uniquesamples[,c(9,9,4,4)]
  # Removing duplicated rows based on the 4th column, keeping the last occurrence in sample IDs (Nov 21, 2023).
  sampleIDs<-sampleIDs %>%
    distinct(UFDI_Label.1, .keep_all = TRUE)
  
  # dim (sampleIDs)
  # sampleIDs[sampleIDs$UFDI_Label =="6188",]
  # sampleIDs[sampleIDs$UFDI_Label =="5002",]
  
  write.table(sampleIDs,file=filename1,sep="\t",row.names=FALSE, col.names=FALSE,
              quote = FALSE)
  
  print("sampleIDs file successfully saved!")
  
  # This is just for making a testing sample
  
  keep <- as.data.frame(sampleIDs$Data_File)
  
  keep$Data_File.1 <- keep[,1]
  
  filename2=paste(opt$dir,"/",opt$output_file_2,".txt",sep='')
  print("filename2")
  print(filename2)
  
  
  write.table(keep,file=filename2,sep="\t",row.names=FALSE, col.names=FALSE,
              quote = FALSE)
  
  print("keep file successfully saved!")
  
  # Make a list of genotyping controls to remove from the FAM file
  
  batchreportcontrols <- batchreport[tolower(batchreport$DNA_Label) == "control", ]
  
  batchreportcontrols$Data_File.1 <- batchreportcontrols$Data_File
  
  removecontrols <- batchreportcontrols[,c(9,10)]
  
  filename3=paste(opt$dir,"/",opt$output_file_3,".txt",sep='')
  print("filename3")
  print(filename3)
  
  write.table(removecontrols,file=filename3,sep="\t",row.names=FALSE, col.names=FALSE,
              quote = FALSE)
  print("controls removed file successfully saved!")
  print("Files successfully created and saved!")

} else {
  print("UFDI chip Batch report is not updated enough. Please find the UFDI_Label for these samples.")
  print("The sample name used was the name of the CEL file")
  column1and2<-pedfile[,1]
  column3and4<- gsub(".CEL", "", column1and2)
  
  sampleIDs <- data.frame(cbind(Data_File=column1and2,Data_File.1=column1and2,UFDI_Label=column3and4,UFDI_Label.1=column3and4))
  
  
  write.table(sampleIDs,file=filename1,sep="\t",row.names=FALSE, col.names=FALSE,
              quote = FALSE)
  
  print("sampleIDs file successfully saved!")

 
  
  
  
  
  
  
  
  # This is just for making a testing sample
  
  keep <- as.data.frame(sampleIDs$Data_File)
  
  keep$Data_File.1 <- keep[,1]
  
  filename2=paste(opt$dir,"/",opt$output_file_2,".txt",sep='')
  print("filename2")
  print(filename2)
  
  
  write.table(keep,file=filename2,sep="\t",row.names=FALSE, col.names=FALSE,
              quote = FALSE)
  
  print("keep file successfully saved!")
  
  # Make a list of genotyping controls to remove from the FAM file
  
  removecontrols<-data.frame((matrix(nrow = 1,ncol=2)))
  colnames(removecontrols)<-c("Data_File","Data_File.1")
  removecontrols[is.na(removecontrols)]<-"ghost"
  
  filename3=paste(opt$dir,"/",opt$output_file_3,".txt",sep='')
  print("filename3")
  print(filename3)
  
  write.table(removecontrols,file=filename3,sep="\t",row.names=FALSE, col.names=FALSE,
              quote = FALSE)
  print("There is no way to know which are the controls, a ghost file was created")
  print("Files successfully created and saved!")
}




# END
