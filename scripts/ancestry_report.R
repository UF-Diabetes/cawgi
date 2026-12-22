################################################
###########     Ancestry_report.R     ##########
################################################
# Authors: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Date of creation: May/4/2022
# Last update: May/4/2022

# This script is to perform all plots required for the correct procedure of ancestry and relatedness section.

################################################
# Libraries
library("optparse")
library(plyr)
library(dplyr)
require(reshape2)
require(grid)
require(ggplot2)
require(RColorBrewer)
#install.packages("devtools")
library(devtools)
#install_github("sa-lee/starmie")
#library(starmie)
library(forcats)
#install.packages("ggthemes")
library(ggthemes)
library(patchwork)
library(factoextra)
library(umap)
library (caret)

################################################
### definition of the inputs

option_list=list(
  make_option(c("-m","--reference_metadata"),type="character", default = NULL, help="reference metadata used in the study"),
  make_option(c("-r","--reference_file"),type="character", default = NULL, help="reference Q file"),
  make_option(c("-a","--reference_fam_file"),type="character", default = NULL, help="fam reference file"),
  make_option(c("-s","--study_file"),type="character", default = NULL, help="Original study Q file"),
  make_option(c("-c","--classification_study_file"),type="character", default = NULL, help="classification study Q file"),
  make_option(c("-k","--king_study_file"),type="character", default = NULL, help="king relatedness results file"),
  make_option(c("-f","--fam_study_file"),type="character", default = NULL, help="fam study file"),
  make_option(c("-t","--output_type"),type="character", default="html", help="type of output file, pdf, html or both options to generate the report"),
  make_option(c("-o","--output_file"),type="character", default="ancestry_report", help="Ancestry html report"),
  make_option(c("-d","--input_dir"),type="character", default="output_folder", help="input folder directory Where the rmd file is"),
  make_option(c("-e","--output_dir"),type="character", default="output_folder", help="output folder directory")
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)

################################################
# opt<-NULL
# opt$reference_metadata<-"/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/refmetadata.txt"
# opt$reference_file<-"/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/reference_extract_SORTED_Pruned_genofiltered.5.Q"
# opt$study_file<-"/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/study_extract_SORTED_Pruned_genofiltered.5.Q"
# opt$king_study_file<-"/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/king.kin0"
# opt$fam_study_file<-"/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/study_extract_SORTED_Pruned_genofiltered.fam"
# opt$input_dir<-"/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/scripts/"
# opt$output_file="ancestry_report"
# opt$output_type<-"html"
# opt$output_dir<-"/Users/leobalzano/Dropbox (UFL)/Diabetes2022/UFDIchip2022/datasets/"



# namestudy<-gsub(".*/(.+).bim", "\\1", opt$study_file)
# completenamestudy<-paste0(namestudy,".bim")
# pathstudy<-gsub(completenamestudy, "\\1", opt$study_file)


################################################

if (opt$output_type == 'both') {
  rmarkdown::render(input = paste(opt$input_dir, "Ancestry_report.rmd", sep = "/"), output_dir =  opt$output_dir , output_file=opt$output_file)
  rmarkdown::render(input = paste(opt$input_dir, "Ancestry_report.rmd", sep = "/"), output_dir =  opt$output_dir , output_file=opt$output_file, output_format = "pdf_document")  
  # rmarkdown::render(input = paste(opt$dir, "Ancestry_report.rmd", sep = "/"), output_dir =  opt$dir , output_file=opt$output_file)
  # rmarkdown::render(input = paste(opt$dir, "Ancestry_report.rmd", sep = "/"), output_dir =  opt$dir , output_file=opt$output_file, output_format = "pdf_document")
} else if (opt$output_type == 'pdf' & opt$output_type != 'html'){
  rmarkdown::render(input = paste(opt$input_dir, "Ancestry_report.rmd", sep = "/"), output_dir =  opt$output_dir , output_file=opt$output_file, output_format = "pdf_document")
  #rmarkdown::render(input = paste(opt$dir, "Ancestry_report.rmd", sep = "/"), output_dir =  opt$dir , output_file=opt$output_file, output_format = "pdf_document")
} else {
  rmarkdown::render(input = paste(opt$input_dir, "Ancestry_report.rmd", sep = "/"), output_dir =  opt$output_dir, output_file=opt$output_file )
  #rmarkdown::render(input = paste(opt$dir, "Ancestry_report.rmd", sep = "/"), output_dir =  opt$dir, output_file=opt$output_file )
}



# opt<-NULL
# opt$reference_metadata<-"/orange/brusko/leobalzano/Admixture/reference/refmetadata.txt"
# opt$reference_file<-"/orange/brusko/leobalzano/UFDIchip/Admixture/QC78_79_80_81_82/results/1000G_keepUFDI_pruned_unrelated.5.Q"
# opt$reference_fam_file<-"/orange/brusko/leobalzano/UFDIchip/Admixture/QC78_79_80_81_82/results/1000G_keepUFDI_pruned_unrelated.fam"
# opt$study_file<-"/orange/brusko/leobalzano/UFDIchip/Admixture/QC78_79_80_81_82/results/UFDI_1000G_merge_pruned.5.Q"
# opt$king_study_file<-"/orange/brusko/leobalzano/UFDIchip/Admixture/QC78_79_80_81_82/results/king.kin"
# opt$fam_study_file<-"/orange/brusko/leobalzano/UFDIchip/Admixture/QC78_79_80_81_82/results/UFDI_1000G_merge_pruned.fam"
# opt$input_dir<-"/orange/brusko/leobalzano/Admixture/scripts"
# opt$output_file="New_ancestry_report_QC78_79_80_81_82"
# opt$output_type<-"html"
# opt$output_dir<-"/orange/brusko/leobalzano/UFDIchip/Admixture/QC78_79_80_81_82/results"

# 
# ml R/4.2
# 
# Rscript /orange/brusko/leobalzano/Admixture/scripts/Ancestry_report.R \
# --reference_metadata=$inp1 --reference_file=$inp2 \
# --reference_fam_file=$inp3 --study_file=$inp4 \
# --king_study_file=$inp5 --fam_study_file=$inp6 --output_file=$output_file \
# --input_dir=$input_dir --output_dir=$output_dir --output_type="html"







