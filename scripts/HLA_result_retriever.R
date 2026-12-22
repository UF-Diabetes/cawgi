################################################
#######     HLAresultRetriever_v3.R     ########
################################################
# Author: Leandro Balzano-Nogueira
# Diabetes Institute, University of Florida (Gainesville)
# Created: August/25/2022
# Last update: September/14/2022

# This is a script to use in hipergator to retrieve the information from SNP2HLAresults, regarding the HLA imputation of the 4-digits haplotypes
# This is the version 3 in which we will also retrieve the probability values of each allele.
# The rationale here is that sometimes the algorithm reports several probable alleles, the idea is that the user decides how to report that result.
# So, now the script will deliver four columns per haplotype the first one and third one with the two haplotypes A1 and A2 and the second and fourth ones, will show the probability values.
# For instance:
# Before:
#           |        HLA_A         |      HLA_A_Probs      |
# Sample1   |      0101;0204       |       0.86;0.93       |
# Sample2   | 0101;0204_0401_0504  |  0.76;0.90_0.73_0.77  |
#
# After:
#           |        HLA_A1         |      HLA_A1_Probs      |        HLA_A2         |      HLA_A2_Probs      |
# Sample1   |         0101          |          0.86          |         0204          |          0.93          |
# Sample2   |         0101          |          0.76          |         0204          |          0.90          |

#
# This means that I will try to find ways to return only one of the haplotypes reported, in case there is more than one.
# Algorithm logic:
# IF more than one THEN report the one with the larger probability.
#     IF more than one haplotype have the same probability value THEN check if they belong to the same 2-digit group
#           IF so THEN report those numbers plus XX (i.e. 01XX)
#     ELSE report both separated with "_" as before.


# As indicated in the Beagle algorithm: "Thus for a genotype probabilities file, the three columns for each individual give the 
# estimated probability that true genotype is 𝐴𝐴, 𝐴𝐵, and 𝐵𝐵 (in that order), being A the presence of the allele and
# B the absence of it."

# IF the result is homozygous (0101;0101) then the probability value reported is the column 1 (Presence-Presence of the gprobs file)
# IF the result is heterozygous (0101;0405) then the probability value reported is the column 2 (Presence-Absence of the gprobs file)

# Also, Since the reference data used does not contain information about HLA_DRB3, HLA_DRB4, and HLA_DRB5, we cannot obtain any result
# So I'll simply remove those three columns via eliminating them from the HLAs_vector

################################################
# Libraries
library("optparse")
library(stringr)
library(dplyr)
library(foreach)
library(doParallel)
library(data.table)

################################################
### definition of the inputs

option_list=list(
  make_option(c("-p","--phased_data"),type="character", default = NULL, help="Phased file obtained from SNP2HLA algorithm"),
  make_option(c("-g","--gprobs_file"),type="character", default = NULL, help="gprobs file obtained from SNP2HLA algorithm"),
  make_option(c("-l","--HLAs_vector"),type="character", default = NULL, help="Vector of HLAs to retrieve"),
  
  make_option(c("-o","--output_file"),type="character", default="HLA_imputation_information", help="Output file name"),
  
  make_option(c("-d","--dir"),type="character", default="output_folder", help="Output directory name")
  
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)

################################################
# Function

HLAresultRetriever<- function (dat,gprobs,vecHLAs) {
  vecsamples<-unique(as.character(as.vector(dat[1,-c(1:2)])))
  AllSamplesandProbs<-loscolumnnames<-allsamples<-allsamplesgprobs<-NULL
  #dim(gprobs)
  # SNP, alleleA alleleB
  #length(vecsamples)*3 +3
  vecsamplesforgprobs<-c("SNP", "alleleA", "alleleB", rep(vecsamples,each=3))
  #length(vecsamplesforgprobs)
  
  gprobs2<-rbind(vecsamplesforgprobs,gprobs)
  #gprobs2[1:10,1:12]
  #dim(gprobs2)
  
  PREallsamples<-NULL
  for (i in 1:length (vecHLAs) ) {
    
    namecitovecHLA<-vecHLAs[i]
    print("#----------#")
    print(namecitovecHLA)
    thestring<-dat[grep(vecHLAs[i],x = dat$V2),2]
    thestring2<-thestring[grep("([0-9]{4})",thestring)]
    thestring2
    dat2<-rbind(dat[2,],dat[dat$V2 %in% thestring2,])
    dat2[,1:10]
    preallsamples<-preallsamplesgprobs<-NULL
    
    gprobs3<-rbind(gprobs2[1,],gprobs2[gprobs2$V1 %in% thestring2,])
    gprobs3[,1:10]
    
    if (nrow(dat2)<2) {
      print(paste (namecitovecHLA, "is absent, No imputation was performed"))
      allsamples<-cbind(allsamples,rep("absent", nrow (allsamples)) )  
    } else {
      PREPREallsamples<-NULL
      for(ii in 1:length (vecsamples)) {
      #for(ii in 15:25) {
        namecitovecsamples<-vecsamples[ii]
        #print(namecitovecsamples)
        datpiece<-cbind(V2=dat2[,2],dat2[,dat2[1,] == namecitovecsamples ])
        #datpiece[2,2]<-"P"
        datpiecegprobs3<-cbind(V2=gprobs3[,1],gprobs3[,gprobs3[1,] == namecitovecsamples ])
        
        PREallele1<-datpiece[datpiece[,2]== "P",1]
        #allele1<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele1)
        
        PREallele2<-datpiece[datpiece[,3]== "P",1]
        #allele2<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele2)
        
        if (length(PREallele1) ==0){
          PREallele1p2 <- PREallele1<-0
        } else if (length(PREallele1) >1){
          PREallele1p2 <- paste(PREallele1, collapse = "___")
        } else {
          PREallele1p2<-PREallele1
        }
        
        if (length(PREallele2) ==0){
          PREallele2p2 <-PREallele2<- 0
          
        } else if (length(PREallele2) >1){
          PREallele2p2 <- paste(PREallele2, collapse = "___")
        } else {
          PREallele2p2<- PREallele2
        }
        
        ####### The modification is here
        
        if (length(PREallele1) >1){
          if (PREallele1p2 != PREallele2p2 ) {
            PREallele1p3<-PREallele1[!(PREallele1 %in% PREallele2)] # Remove preallele2 from preallele1
            allele1prob<-datpiecegprobs3 [datpiecegprobs3[,1] %in% PREallele1p3,3] # Retain the probabilities without preallele2
            #allele1prob<- c(allele1prob[1:(length(allele1prob)-1)],0.523)
            #max(allele1prob)
            theposition<-which(allele1prob %in% max(allele1prob) )
            #theposition<-c(40,1)
            allele1prob2<- allele1prob[theposition]
            
            if (length(allele1prob2) ==0){
              allele1prob2 <- 0
            }
            if (length(allele1prob2) >1){
              allele1prob3 <- paste(allele1prob2, collapse = "_")
            }
            
            allele1prob2
            PREallele1<-datpiecegprobs3 [datpiecegprobs3[,3] %in% allele1prob2,1]
            if (length(PREallele1)>1) {
              allele1<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele1)  
              allele1<-paste(allele1, collapse = "_")
            } else {
              allele1<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele1)  
            }
            if (length(allele1prob2)>1) {
              allele1prob2<-allele1prob3
            }
            
            
            
          } else { 
            allele1prob2<-datpiecegprobs3 [datpiecegprobs3[,1] %in% PREallele1,2]
            allele1<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele1)
          }
          #preallsamplesgprobs<-c(preallsamplesgprobs,allele1prob2)
        } else {
          if (PREallele1p2 != PREallele2p2 ) {
          
          allele1prob2<-datpiecegprobs3 [datpiecegprobs3[,1] %in% PREallele1,3]
          if (length(allele1prob2) == 0) {
            allele1prob2<- 0 
          } else {}
          allele1<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele1)
          } else {
            allele1prob2<-datpiecegprobs3 [datpiecegprobs3[,1] %in% PREallele1,2]
            allele1<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele1)
          }
        }
        
        if (length(PREallele2) >1){
          if (PREallele1p2 != PREallele2p2 ) {
            PREallele2p3<-PREallele2[!(PREallele2 %in% PREallele1)] # Remove preallele2 from preallele1
            allele2prob<-datpiecegprobs3 [datpiecegprobs3[,1] %in% PREallele2p3,3]
            #allele1prob<- c(allele1prob[1:(length(allele1prob)-1)],0.523)
            max(allele2prob)
            theposition<-which(allele2prob %in% max(allele2prob) )
            #theposition<-c(40,1)
            allele2prob2<- allele2prob[theposition]
            
            if (length(allele2prob2) ==0){
              allele2prob2 <- 0
            }
            if (length(allele2prob2) >1){
              allele2prob3 <- paste(allele2prob2, collapse = "_")
            }
            
            PREallele2<-datpiecegprobs3 [datpiecegprobs3[,3] %in% allele2prob2,1]
            if (length(PREallele2)>1) {
              allele2<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele2)  
              allele2<-paste(allele2, collapse = "_")
            } else {
              allele2<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele2)  
            }
            if (length(allele2prob2)>1) {
              allele2prob2<-allele2prob3
            }
            
            
          } else { 
            allele2prob2<-datpiecegprobs3 [datpiecegprobs3[,1] %in% PREallele2,2]
            allele2<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele2)
          }
          #preallsamplesgprobs<-c(preallsamplesgprobs,allele2prob2)
        } else {
          if (PREallele1p2 != PREallele2p2 ) {
          allele2prob2<-datpiecegprobs3 [datpiecegprobs3[,1] %in% PREallele2,3]
          
          if (length(allele2prob2) == 0) {
            allele2prob2<- 0 
          } else {}
          
          allele2<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele2)
          } else {
            allele2prob2<-datpiecegprobs3 [datpiecegprobs3[,1] %in% PREallele2,2]
            allele2<-gsub("^[^_]*_[^_]*.(*)", "\\1", PREallele2)
          }
        }
        
        vectorofcolumns<- c(namecitovecsamples,allele1,allele1prob2,allele2,allele2prob2)
        #print("length(vectorofcolumns)")
        #print(length(vectorofcolumns))
        PREPREallsamples<-rbind (PREPREallsamples,vectorofcolumns)
        colnames(PREPREallsamples)<-c("Sample",paste0(namecitovecHLA,"_1"),paste0(namecitovecHLA,"_1_Prob"),paste0(namecitovecHLA,"_2"),paste0(namecitovecHLA,"_2_Prob"))
      } 
      #PREPREallsamples[2,1]<-"culo"
      rownames(PREPREallsamples)<-PREPREallsamples[,1];PREPREallsamples<-PREPREallsamples[,-1]
      
      #print("PREPREallsamples")
      #print(PREPREallsamples)
      #namecitovecHLA
      #allsamples<-cbind(allsamples,preallsamples)
      #allsamplesgprobs<-cbind(allsamplesgprobs,preallsamplesgprobs)
      
    }
    PREallsamples<-cbind(PREallsamples,PREPREallsamples)
    #print("PREallsamples")
    #print(PREallsamples)
  }
  
  return(PREallsamples)
}

################################################
# Loading data
print("#-------------------------#")
print("Processing data, please wait...")


# dat<-read.table("~/Dropbox (UFL)/Diabetes2022/UFDIchip2022/HLA_imputation/QC39_40_41.bgl.phased", quote="\"", comment.char="")
# dat<-read.table("~/Dropbox (UFL)/Diabetes2022/UFDIchip2022/HLA_imputation/QC69_70_71.bgl.phased", quote="\"", comment.char="")
# dat<-read.table ("/orange/brusko/leobalzano/UFDIchip/HLA_imputation/Relatedness_for_Greiff_Lab/Relatedness_for_Greiff_Lab.bgl.phased", quote="\"", comment.char="")
# dim(dat)
# dat[1:10,1:10]
dat <- read.table(file = opt$phased_data, quote="\"", comment.char="")

# gprobs<- read.table("~/Dropbox (UFL)/Diabetes2022/UFDIchip2022/HLA_imputation/HLA_imputation_ResulttoShare/QC39_40_41.bgl.gprobs", quote="\"", comment.char="")
# gprobs<- read.table("~/Dropbox (UFL)/Diabetes2022/UFDIchip2022/HLA_imputation/QC69_70_71.bgl.gprobs", quote="\"", comment.char="")
# gprobs<- read.table("/orange/brusko/leobalzano/UFDIchip/HLA_imputation/Relatedness_for_Greiff_Lab/Relatedness_for_Greiff_Lab.bgl.gprobs", quote="\"", comment.char="")

#gprobs[1:10,1:10]
gprobs <- read.table(file = opt$gprobs_file, quote="\"", comment.char="")


#string1<-"HLA_A,HLA_B,HLA_C,HLA_DPA1,HLA_DPB1,HLA_DQA1,HLA_DQB1,HLA_DRB1,HLA_DRB3,HLA_DRB4,HLA_DRB5"
#string1<-"HLA_A,HLA_B,HLA_C,HLA_DPA1,HLA_DPB1,HLA_DQA1,HLA_DQB1,HLA_DRB1"
#vec<-c(strsplit(string1, ",")[[1]])
#vecHLAs<-vec

vecHLAs<-c(strsplit(opt$HLAs_vector, ",")[[1]])
  

################################################

res<-HLAresultRetriever (dat,gprobs,vecHLAs)
print("#-------------------------#")
print("Saving the output files")
filename=paste(opt$dir,"/",opt$output_file,".txt",sep='')
print("filename")
print(filename)

write.table(res,file=filename, sep="\t", quote = FALSE)

print("HLAs successfully retrieved!")
print("Files successfully created and saved!")


res[1:20,c(1:2)]
