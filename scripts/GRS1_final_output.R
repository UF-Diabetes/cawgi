###################################################
#     GRS1_final_output_forTOPMed_versionR3.R     #
###################################################
# Author: Leandro Balzano-Nogueira
# leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Created: Jan/12/2024
# Last update: Jan/12/2024

# This script is to format the final output of the GRS1 calculations with results provided by 
# The version R3 of the TOPMed imputation server.


################################################
# Libraries

print("############################")
print("######     Step 8     ######")
print("############################")
print("GRS1 final output")
print("")
print("")


library("optparse")
library("dplyr")
################################################
### definition of the inputs
option_list=list(
  make_option("--additive_table",type="character", default = NULL, help="GRS1 scores table output file"),
  make_option("--model",type="character", default = NULL, help="King model"),
  make_option("--hla_GRS",type="character", default = NULL, help="GRS of HLA alleles"),
  
  #make_option(c("-n","--name"), type="character",default = "output", help="Insert the name you want your output to have "),
  make_option(c("-o","--output_file"),type="character", default="Output_Formatted", help="Output file name"),
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
  
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)

# opt = NULL
# opt$additive_table<-"/orange/brusko/leobalzano/UFDIchip/GRSs/results/QC71_72_73_74_75/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_additive.raw"
# opt$model<-"/orange/brusko/leobalzano/UFDIchip/GRSs/data/King_GRS1_model.txt"
# opt$hla_GRS<-"/orange/brusko/leobalzano/UFDIchip/GRSs/results/QC71_72_73_74_75/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical_Scored.txt"
# opt$output_file<-"Output_Formatted"
# opt$dir<-"/orange/brusko/leobalzano/UFDIchip/GRSs/results/QC71_72_73_74_75"


# VersionR3 of TOPMed imputation server.
# opt = NULL
# opt$additive_table<-"/orange/brusko/UFDIchip/pipeline_2.0/GRSs/results/all_plates39_82_together_for_TOPMed_reRun/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_additive.raw"
# # For TOPMed version 2 use the following input 2:
# # opt$model<-"/orange/brusko/UFDIchip/pipeline_2.0/GRSs/data/King_GRS1_model.txt"
# 
# # For TOPMed version 3 use the following input 2:
# opt$model<-"/orange/brusko/UFDIchip/pipeline_2.0/GRSs/data/King_GRS1_model_forTOPMed_versionR3.txt"
# 
# opt$hla_GRS<-"/orange/brusko/UFDIchip/pipeline_2.0/GRSs/results/all_plates39_82_together_for_TOPMed_reRun/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical_Scored.txt"
# opt$output_file<-"Output_Formatted"
# opt$dir<-"/orange/brusko/UFDIchip/pipeline_2.0/GRSs/results/all_plates39_82_together_for_TOPMed_reRun"

################################################
# Loading data
print("#-------------------------#")
print("Loading data")
SNPdata <- read.table(file=opt$additive_table, header= TRUE)
print(head(SNPdata))

themodel <- read.table(file=opt$model, header= TRUE)
print(head(themodel))

hla_grs <- read.table(file=opt$hla_GRS, header= TRUE)
print(head(hla_grs))

preinputname<-opt$additive_table
preinputname2<-sub(pattern = ".raw","",preinputname)
inputname<-sapply(strsplit(preinputname2,"/"),`[`,length(sapply(strsplit(preinputname2,"/"),`[`)))


# Filter to only the SNPs in this particular model and order the SNPs

modelSNPs <- themodel$SNP

labels <- c("FID","IID",modelSNPs)

SNPnames_EA <- colnames(SNPdata)

SNPnames <- sub("_.*", "", SNPnames_EA)

colnames(SNPdata) <- SNPnames

setdiff(SNPnames,labels )
SNPnames %in%labels


testeo<-try(SNPsinmodel <- SNPdata[,labels], silent=TRUE)
if ( class(testeo)=="try-error" ) {
  print("Some SNPs are absent, make sure you unzip all chromosomes")
} else {}
SNPsinmodel <- SNPdata[,labels]

# Calculate allele frequencies from SNPdata

SNPdata_sums <- SNPsinmodel %>% summarize_if(is.numeric, sum, na.rm=TRUE)

totalalleles <- nrow(SNPsinmodel)*2

SNPdata_allelefreq <- as.data.frame(t(SNPdata_sums[,2:29]/totalalleles))

colnames(SNPdata_allelefreq) <- "AF_our_data"

SNPdata_allelefreq$SNP <- row.names(SNPdata_allelefreq)


# Compare our allele freq with the model allele freq

compare_allelefreq <- merge(themodel[,c(1:3,7)], SNPdata_allelefreq)

compare_allelefreq$freq_comparison <- NA
compare_allelefreq$freq_comparison[compare_allelefreq$AF < 0.5 & compare_allelefreq$AF_our_data < 0.5] <- "OK"
compare_allelefreq$freq_comparison[compare_allelefreq$AF > 0.5 & compare_allelefreq$AF_our_data > 0.5] <- "OK"
compare_allelefreq$freq_comparison[compare_allelefreq$AF < 0.5 & compare_allelefreq$AF_our_data > 0.5] <- "CHECK"
compare_allelefreq$freq_comparison[compare_allelefreq$AF > 0.5 & compare_allelefreq$AF_our_data < 0.5] <- "CHECK"

# If any of the "checks" are G<->C or A<->T then need to investigate further

# Set up model in SNP order as in SNPsinmodel

themodel <- rbind(themodel, rep(NA, ncol(themodel)) )
themodel <- rbind(themodel, rep(NA, ncol(themodel)) )

themodel$SNP[29] <- "FID"
themodel$SNP[30] <- "IID"

row.names(themodel) <- themodel$SNP

model_ordered <- themodel[labels,]

model_ordered_forcalc <- model_ordered[c(3:30),]

SNPsinmodel_forcalc <- SNPsinmodel[,c(3:30)]

model_ordered_forcalc <- as.data.frame(model_ordered_forcalc[,c(1,4)])

model_ordered_forcalc_t <- as.data.frame(t(model_ordered_forcalc[,2]))
colnames(model_ordered_forcalc_t) <- modelSNPs

n_subjects <- nrow(SNPdata)

model_ordered_forcalc_t_repeat <- rbind(model_ordered_forcalc_t, model_ordered_forcalc_t[rep(1, n_subjects-1), ])

# Calculate non-HLA GRS

weighted <- SNPsinmodel_forcalc*model_ordered_forcalc_t_repeat

nonHLA_GRS <- apply(weighted, 1, sum)

nonHLA_GRS <- as.data.frame(nonHLA_GRS)

nonHLA_GRS$IID <- SNPsinmodel$IID

# Load HLA GRS and add to nonHLA and normalize by number of loci

#HLA_GRS <- read.table("../hla-prs-toolkit-0.22a/20221114_Batch04_TOPMed_GRS1_GRCh38_all_chr_removemultiallelic_rsids_Categorical_Scored.txt",header = TRUE)

HLA_and_nonHLA <- merge(nonHLA_GRS, hla_grs)

HLA_and_nonHLA_scoresonly <- HLA_and_nonHLA[,c(2,4)]

HLA_and_nonHLA$HLAnonHLAsum <- rowSums(HLA_and_nonHLA_scoresonly)

HLA_and_nonHLA$GRS1 <- HLA_and_nonHLA$HLAnonHLAsum/57

HLA_and_nonHLA <- HLA_and_nonHLA[,c(3,1,4,2,5,6)]

colnames(HLA_and_nonHLA)[3] <- "HLA_GRS"

HLA_and_nonHLA_for_merge <- HLA_and_nonHLA[,c(2,6)]

vecnames<-HLA_and_nonHLA_for_merge[,1]
#vecnames
finalvecnames<-sapply(strsplit(vecnames,"_"),`[`,3 )
#finalvecnames

testeo<-cbind(vecnames,finalvecnames)
#print(testeo)

HLA_and_nonHLA_for_merge[,1]<-finalvecnames

colnames(HLA_and_nonHLA_for_merge) <- c("Sample_Name", "GRS1_score")

print("Head of Final Output")
print (head( HLA_and_nonHLA_for_merge))

print("#-------------------------#")
print("Saving the output data")
filename=paste(opt$dir,"/",inputname,"_",opt$output_file,".txt",sep='')
print("filename")
print(filename)

write.table(HLA_and_nonHLA_for_merge, file = filename, row.names = FALSE, quote = FALSE)
#write.table(QC_cel_files2, file = filename, row.names = FALSE)


print("GRS1 data successfully calculated and formatted!")

# #########
# # Format .map, .ped results for nonHLA SNPs and HLA calls from Sharp et al
# # to append to file in addition to reported race and donor type
# 
# map <- read.table("../hla-prs-toolkit-0.22a/Data/20221114_Batch04_TOPMed_GRS1_GRCh38_all_chr_removemultiallelic_rsids_compoundgeno.map", 
#                   header = FALSE)
# 
# # --tab --recode in plink to be able to import ped
# 
# ped <- read.table("../hla-prs-toolkit-0.22a/Data/20221114_Batch04_TOPMed_GRS1_GRCh38_all_chr_removemultiallelic_rsids_compoundgeno.ped", 
#                   header = FALSE, sep = "\t")
# 
# HLA_call <- read.table("../hla-prs-toolkit-0.22a/Data/20221114_Batch04_TOPMed_GRS1_GRCh38_all_chr_removemultiallelic_rsids_Dosages.txt", 
#                        header = TRUE)
# 
# HLA_call$High_risk_HLA <- ifelse(HLA_call$DR3 == 0 & HLA_call$DR4 == 0, "DRX/X", 
#                                  ifelse(HLA_call$DR3 == 1 & HLA_call$DR4 == 0, "DR3/X",
#                                         ifelse(HLA_call$DR3 == 0 & HLA_call$DR4 == 1, "DR4/X",
#                                                ifelse(HLA_call$DR3 == 2 & HLA_call$DR4 == 0, "DR3/3",
#                                                       ifelse(HLA_call$DR3 == 0 & HLA_call$DR4 == 2, "DR4/4",
#                                                              ifelse(HLA_call$DR3 == 1 & HLA_call$DR4 == 1, "DR3/4",
#                                                                     NA))))))
# 
# HLA_call_for_merge <- HLA_call[,c(2,5)]
# colnames(HLA_call_for_merge)[1] <- "case_id"
# 
# map_t <- as.data.frame(t(map))
# map_t_rsid <- map_t[2,]
# 
# ped_for_merge <- ped[,c(2,7:36)]
# row.names(ped_for_merge) <- ped[,2]
# colnames(ped_for_merge) <- c("case_id",map_t_rsid)
# 
# # Import cohort information to filter genotypes to intended cohort and merge
# # with genotypes, HLA calls, and GRS
# 
# library(readxl)
# cohortinfo <- read_excel("../Table_S01_ufdichip_cohort_edited.xlsx")
# 
# ped_for_merge_cohort <- merge(ped_for_merge, cohortinfo, all.y = TRUE)
# ped_for_merge_cohort_HLA <- merge(ped_for_merge_cohort, HLA_call_for_merge, all.x = TRUE)
# ped_for_merge_cohort_HLA_GRS <- merge(ped_for_merge_cohort_HLA, HLA_and_nonHLA_for_merge,
#                                       all.x = TRUE)
# 
# ped_for_merge_cohort_HLA_GRS_ordered <- ped_for_merge_cohort_HLA_GRS[,c(1,34:35,2:31,39:40)]
# 
# colnames(ped_for_merge_cohort_HLA_GRS_ordered)[2] <- "reported_race"
# colnames(ped_for_merge_cohort_HLA_GRS_ordered)[3] <- "donor_type"


# Export

# write.table(ped_for_merge_cohort_HLA_GRS_ordered,"20221114_Table_S06_GRS1_TOPMed_Imputed.txt", 
#             sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)


# END














