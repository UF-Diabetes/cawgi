################################################
##########     merge_list_creator.R    #########
################################################
# Author: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Created: Dec/8/2022
# Last update: Feb/6/2024

# This script is to create the merge list file.txt required to merge all the SNPs retained from each chromosome.


################################################
# Libraries

print("############################")
print("######     Step 2     ######")
print("############################")
print("merge-list creator")
print("")
print("")



library("optparse")

################################################
### definition of the inputs
option_list=list(
  make_option(c("-i","--input_dir"),type="character", default = NULL, help="Path to input directory"),
  #make_option(c("-c","--CEL_files"),type="character", default = NULL, help="Original list of the CEL files"),
  
  #make_option(c("-n","--name"), type="character",default = "output", help="Insert the name you want your output to have "),
  make_option(c("-o","--output_file"),type="character", default="template_to_merge", help="Output file name"),
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
  
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)

################################################
# Loading data

# Input
# dir = "/orange/brusko/leobalzano/UFDIchip/GRSs/results/QC69_70_71_72_73"
#opt<-NULL
#opt$input_dir<-"/orange/brusko/leobalzano/UFDIchip/GRSs/results/QC45_47_48"
#opt$dir<-"/orange/brusko/leobalzano/UFDIchip/GRSs/results/QC45_47_48"
#opt$input_dir<-"/orange/brusko/leobalzano/requests/CarolynMcGrail_Feb212023/results/QC69_70_71_72_73"
#opt$dir<-"/orange/brusko/leobalzano/requests/CarolynMcGrail_Feb212023/results/QC69_70_71_72_73"

#opt<-NULL
#opt$input_dir<-"/orange/brusko/UFDIchip/pipeline_2.0/GRSs/results/all_plates39_82_together_for_TOPMed_reRun/T2DGRS"
#opt$dir="/orange/brusko/UFDIchip/pipeline_2.0/GRSs/results/all_plates39_82_together_for_TOPMed_reRun/T2DGRS"


allfiles<-list.files(path=opt$input_dir, pattern=NULL, all.files=FALSE, full.names=FALSE)
preordervec<-paste0 ("chr",seq(1:22))

print("allfiles")
print(allfiles)

# beds
allbeds<- allfiles[grep(".bed",x=allfiles)]
elprefijo<-sapply(strsplit(allbeds[1], split='chr', fixed=TRUE), function(x) (x[1]))
elsufijo<-sub(".*\\.",".",allbeds[1])
ordervec<-paste0(elprefijo,preordervec,elsufijo)

allbeds<-allbeds[order(match(allbeds, ordervec))]
print("allbeds")
print(allbeds)

# bims
allbims<- allfiles[grep(".bim",x=allfiles)]
elprefijo<-sapply(strsplit(allbims[1], split='chr', fixed=TRUE), function(x) (x[1]))
elsufijo<-sub(".*\\.",".",allbims[1])
ordervec<-paste0(elprefijo,preordervec,elsufijo)

allbims<-allbims[order(match(allbims, ordervec))]
print("allbims")
print(allbims)

# fams
allfams<- allfiles[grep(".fam",x=allfiles)]
elprefijo<-sapply(strsplit(allfams[1], split='chr', fixed=TRUE), function(x) (x[1]))
elsufijo<-sub(".*\\.",".",allfams[1])
ordervec<-paste0(elprefijo,preordervec,elsufijo)

allfams<-allfams[order(match(allfams, ordervec))]
print("allfams")
print(allfams)


themerge<-cbind(allbeds,allbims,allfams)

print("themerge")
print(themerge)

################################################
print("#-------------------------#")
print("Saving the template file to merge the data")
filename=paste(opt$dir,"/",opt$output_file,".txt",sep='')
print("filename")
print(filename)

write.table(themerge, file = filename, row.names = FALSE, quote = FALSE, col.names = FALSE)
#write.table(QC_cel_files2, file = filename, row.names = FALSE)


print("template file to merge the data successfully created")

