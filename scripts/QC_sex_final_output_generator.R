################################################
####     QCsex_Final_Output_generator.R     ####
################################################
# Author: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Created: August/08/2024
# Last update: August/08/2024

# This script is to generate a final output comparing reported and inferred sex, as a Quality control checkpoint.


# This script will be part of step 21 of the main branch of the UFDIchip pipeline.

# It uses as input the files: Output_QCXX_to_YY_sex_check.txt and Reported_Sex_2024_08_08.xlsx.
# To generate an output called  Final_Output_QCXX_to_YY_sex_check

################################################
# Libraries
library("optparse")
library(stringr)
library(dplyr)
library(foreach)
library(doParallel)
library(data.table)
library (vcfR)
library (readxl)

################################################
### definition of the inputs

option_list=list(
  make_option(c("-i","--inferred_sex_input"),type="character", default = NULL, help="txt file with the inferred sex obtained from plink"),
  make_option(c("-r","--reported_sex_input"),type="character", default = NULL, help="xlsx or txt file with the up-to-date reported sex obtained from pizzatracker"),
  
  make_option(c("-s","--output_file"),type="character", default="Final_Output_QCsex_check", help="Output file 1 name. Final_Output_QCsex_check"),
  #make_option(c("-k","--output_file_2"),type="character", default="keep", help="Name of the file where only the plates in the batch report are kept"),
  #make_option(c("-r","--output_file_3"),type="character", default="controls_removed", help="Removing the controls from the file"),
  
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
  
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)
#opt=NULL
#opt$inferred_sex_input <- "/orange/brusko/UFDIchip/pipeline_2.0/QC39_to_86/Output_QC39_to_86_sex_check.txt"
#opt$reported_sex_input <- "/orange/brusko/UFDIchip/pipeline_2.0/src/QCsex_Checkpoint_Ryan/Reported_Sex_2025_09_18.xlsx"
#filename="HLA_DR_main_results_Plates_39_40_41"
#opt$output_file_1<-filename

################################################
# Loading data
print("#-------------------------#")
print("Processing data, please wait...")

inferred <- read.table(file=opt$inferred_sex_input, header= TRUE)
inferred <- inferred[,-1]
colnames(inferred)<- c("Donation_ID", "inferred_sex", "F")
print(head(inferred))
dim(inferred)
#inferred[duplicated(inferred),]

# function to detect if reported sex file is an Excel spreadsheet or a text file

read_auto <- function(file_path) {
   ext <- tools::file_ext(file_path)

   if (ext == "xls" || ext == "xlsx") {
      cat("Reported sex is in Excel format, reading with read_excel()\n")
      data <- read_excel(file_path)
   } else if (ext == "csv") {
      cat("Detected CSV file, opting with read.csv.\n")
      data <- read.csv(file_path)
   } else if (ext == "txt" || ext == "tab" || ext == "tsv") {
      cat("Detected text file, reading with read.delim.\n")
      data <- read.delim(file_path, sep=NULL)
   } else {
      stop("Unsupported file format.")
   }
   return(data)
}


reported <- data.frame(read_auto(opt$reported_sex_input))
colnames(reported)<- c("Donation_ID", "reported_sex")
reported$reported_sex<- tolower(reported$reported_sex)
reported<- unique(reported)
head(reported)
dim (reported)
#reported[duplicated(reported),]
anyNA(reported$reported_sex)



# merge both datasets:
dat<- merge (inferred,reported, by = "Donation_ID", all.x = TRUE); dim(inferred);dim(reported);dim (dat)
#table(duplicated (dat))
#dat[duplicated(dat),]
dat[is.na(dat$inferred_sex),]
dat[is.na(dat$reported_sex),]
#datNAs<-dat[is.na(dat$reported_sex),]
#reported[reported$Donation_ID %in% datNAs$Donation_ID, ]

# If absent in reported, add "unknown" as the word that has been used in pizza tracker
dat$reported_sex[is.na(dat$reported_sex)]<- "unknown"

# If 0 in inferred, put "not_inferred"
dat$inferred_sex[dat$inferred_sex == 0]<- "not_inferred"


# Creating the "comparison" column
dat$comparison<- ifelse (dat$inferred_sex == dat$reported_sex, "ok", "CHECK")

# Order by 'comparison' column, putting 'CHECK' first
dat_sorted <- dat[order(dat$comparison != "CHECK", dat$comparison), ]

table (dat_sorted$comparison)
thechecks<-dat_sorted[dat_sorted$comparison == "CHECK",]

print("Inferred vs Reported sex")
print(table (thechecks$inferred_sex, thechecks$reported_sex))

# 

print("#-------------------------#")
print("Saving the output files")
filename1=paste(opt$dir,"/",opt$output_file,".txt",sep='')
print("filename1")
print(filename1)



write.table(dat_sorted,file=filename1,sep="\t",row.names=TRUE, col.names=TRUE,
            quote = FALSE)

print("QCsex check final Output successfully created and saved!")

# END
