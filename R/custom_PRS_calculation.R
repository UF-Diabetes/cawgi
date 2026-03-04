####################################################################################################


######################################################
## Custom additive polygenic risk score calculation ##
######################################################
# Authors: Jeremy R B Newman, Leandro Balzano-Nogueira
# jrbnewman@ufl.edu, leobalzano@ufl.edu
# Diabetes Institute, University of Florida (Gainesville)
# Created: 2025/11/21
# Last update: 2025/11/21

# This script runs a custom polygenic risk score calculation (additive model only)
# on a genotyped sample using a user-defined weight file.



# This script is to create a table of proxy SNPs in case some of them are required for a particular
# GRS calculation.

# Libraries
	library(optparse)
	library(dplyr)
	library(data.table)
	library(vcfR)
	
# Parse arguments

option_list <- list(
	# Inputs
	make_option("--input-path", type="character", dest="input.path", default=NULL,
	            help = "Base path to TOPMed-imputed genotyping data"),
	make_option("--prs-file", type="character", dest="prs.file", default=NULL,
	            help = "Full path to PRS file to run"),
		
	# Paths to executables needed
	make_option("--plink-path", type="character", dest="plink.path",
	            default=Sys.which("plink"), help = "Full path to PLINK 1.9 executable"),
	make_option("--topld-path", type="character", dest="topld.path",
	            default=Sys.which("topld_api"), help = "Full path to topLD executable"),
	make_option("--bcftools-path", type="character", dest="bcftools.path",
	            default=Sys.which("bcftools"), help = "Full path to topLD executable"),

	# Proxy finder paramters
	make_option("--topld-pop", type="character", dest="topld.pop", default="EUR",
	            help = "TOPMed population reference panel. This will be used to fetch 
                            proxy SNPs [default: %default%]"),
	make_option("--topld-r2", type="double", dest="topld.r2", default=0.8,
	            help = "Minimum R^2 threshold for proxy SNPs [default: %default%]"),
	make_option("--topld-dprime", type="double", dest="topld.dprime", default=0.8,
	            help = "Minimum D-prime threshold for proxy SNPs [default: %default%]"),
	make_option("--topld-maf", type="double", dest="topld.maf", default=NULL,
	            help = "Minimum minor allele frequency for proxy SNPs [default: %default%]"),
	make_option("--out-path", type="character", dest="out.path", default=NULL,
	            help = "Output path"),

	# Add imputation filtering parameters too
	make_option("--proxy-distance", type="double", dest="proxy.distance", default=1000000,
	            help = "Maximum distance between proxy and input SNP [default: %default%]"),
	make_option("--imputation-cs", type="double", dest="impute.cs", default=0.95,
	            help = "Minimum average imputation confidence score  [default: %default%]"),
	make_option("--imputation-r2", type="double", dest="impute.r2", default=0.95,
	            help = "Minimum imputation correlation [default: %default%]")
	)
	
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args


print("opt")
print (opt)

####
message("Reading post-imputation VCF info...")

# Get list of VCFs
 vcf_files <- list.files(opt$input.path, pattern="\\.info\\.gz$", full.names=TRUE, recursive=TRUE)
 vcf_paths <- vcf_files[grepl(paste0(opt$input.path,"/chr_([1-9]|1[0-9]|2[0-2]|X|Y|M)/"),
                        vcf_files)]
 	   ## just in case there are other directories here, we just want the ones containing
	   ## topmed output


vcf_list <- list()

# read in INFO.gz and extract necessary columns

for (v in 1:length(vcf_paths)) {
   print(v)
   vcf_list[[v]] <- data.table::as.data.table(read.table(pipe(paste0("gunzip -c ",vcf_paths[v],
                    " |grep -v '##'| cut -f1-5,8 "))))
   vcf_list[[v]]$imputation_status <- sapply(strsplit(as.character(vcf_list[[v]]$V6), ";"), "[", 1)
   vcf_list[[v]]$imputation_CS <- gsub(".*;?AVG_CS=([0-9.]+);?.*", "\\1", vcf_list[[v]]$V6)
   vcf_list[[v]]$imputation_R2 <- gsub(".*;?R2=([0-9.]+);?.*", "\\1", vcf_list[[v]]$V6)
   vcf_list[[v]]$imputation_MAF <- gsub(".*;?MAF=([0-9.]+);?.*", "\\1", vcf_list[[v]]$V6)
   vcf_list[[v]]$imputation_AF <- gsub(".*AF=([0-9.]+);?.*", "\\1", vcf_list[[v]]$V6)

   vcf_list[[v]]$V6 <- NULL
   names(vcf_list[[v]]) <- c("chr","pos","rsID","ref","alt",
                            "imputation_status","imputation_CS",
			    "imputation_R2","imputation_MAF",
			    "imputation_AF")
   }
print(Sys.time())
vcf.all <- dplyr::bind_rows(vcf_list, .id="chrom.set")


# ID PRS variants in VCF and those that are missing
message("Reading PRS weights definition file...")
weights <- read.table(opt$prs.file, sep = "\t" , header=T, na.strings=c(""))

prs.snps.in.vcf <- intersect(weights$SNP, vcf.all$rsID)
prs.snps.missing <- setdiff(weights$SNP, prs.snps.in.vcf)

message("The following SNPs are not found in your VCF files: ")
message(paste(prs.snps.missing, collapse = "\n"))
message("Attempting to find suitable proxy SNPs using TOP-LD...")

if (length(prs.snps.missing) > 0) {
   weights.miss <- weights[weights$SNP %in% prs.snps.missing,]

   # Non-matchers: use topLD to find proxies
   ## Ensure you have downloaded the topld_api from https://github.com/linnabrown/topld_api
   ## and either copied the topld_api binary to wherever your binaries are located
   ## (e.g. /usr/local/bin/ or /path/to/your/conda_environment/bin)
   
   ## or added the path to the topld_api binary in your $PATH environmental variable
   ## (e.g. export PATH=$PATH:/path/to/topld_api)

   opt$topld.pop <- "EUR"
   opt$topld.r2 <- 0.8
   opt$topld.dprime <- 0.8
   opt$topld.maf <-  0.05

   topld_bin_path <- opt$topld.path
   min_r2 <- ifelse(is.null(opt$topld.r2), 0.7, as.numeric(opt$topld.r2))
   min_d <- ifelse(is.null(opt$topld.dprime), 0.7, as.numeric(opt$topld.dprime))
   min_maf <- ifelse(is.null(opt$topld.maf), 0.1, as.numeric(opt$topld.maf))

   require(dplyr)
   #require(data.table)
   try(suppressWarnings(Sys.chmod(topld_bin_path, mode = "0755")), silent=TRUE)

   # set up final list objects to store data from each population

   snp_list <- prs.snps.missing
   proxies.list <- list()
   annot.list <- list()
   # Iterate over list of SNPs
   # use tempfile() to create temporary input and output files
   message("Running TopLD...")
   snp_list <- snp_list[is.na(snp_list) == FALSE]
   for (s in snp_list) {
       if (is.na(s) == TRUE) { next } else {
       # Set up temporary I/O
       inTmp <- tempfile(pattern = "topld_in", fileext=".txt")
       ldTmp <- tempfile(pattern = "topld_outLD", fileext=".txt")
       annotTmp <- tempfile(pattern = "topld_outAnnot", fileext=".txt")
       writeLines(s, inTmp)

       # Run topLD
       args <- c("-pop", opt$topld.pop,
       "-thres", as.character(min_r2),
       "-maf", as.character(min_maf),
       "-inFile", inTmp,
       "-outputLD", ldTmp,
       "-outputInfo", annotTmp)

       message(paste0("[TOPLD] Fetching proxy SNPs for ", s, " in the ", opt$topld.pop,
                      " population..."))
       stdout_stderr <- system2(topld_bin_path, args = args, stdout = TRUE, stderr = TRUE)

       # Read in temporary output files and store in list objects
       if(!file.exists(ldTmp) || file.size(ldTmp) == 0) {
           message(paste0("No fetchable proxy SNPs for ", s, " in the ", , " population. 
                           Variant may be missing from reference panel"))
           next
           }
   s2 <- gsub(":","_",s)
   read.delim(ldTmp, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE,
             colClasses=c("REF1"="character","REF2"="character","ALT1"="character",
	                  "ALT2"="character")) %>%
	     dplyr::mutate(across(everything(), as.character)) -> proxies.list[[s2]]
	     read.delim(annotTmp, sep = "\t", header = TRUE, stringsAsFactors = FALSE,
	                check.names = FALSE, colClasses="character") %>%
	     dplyr::mutate(across(everything(), as.character)) -> annot.list[[s2]]
   }
   }
	     
	     
	     proxy.set <- dplyr::bind_rows(proxies.list, .id="input_snp")
	     input.set <- dplyr::bind_rows(annot.list, .id="input_snp")

	     names(proxy.set) <- c("input_snp","chrom","input_snp_pos","proxy_snp_pos",
	                           "input_snp_r2","input_snp_Dprime","input_snp_rsID",
				   "proxy_snp_rsID","input_snp_MAF","proxy_snp_MAF",
				   "input_snp_ref_allele","proxy_snp_ref_allele",
	      		      "LD_correlation_sign","input_snp_alt_allele",
		      "proxy_snp_alt_allele", "marker2-CADD_phred/pLI_ExAC",
                      "marker2-fathmm_XF_coding_or_noncoding",
		      "marker2-FANTOM5-EnhancerAnnotation/cCRE-Classification",
		      "marker2-GWAS_catalog","marker2-GeneName",
		      "marker2-LocationRelativeToGene","Source")

	      proxy.set <- proxy.set[, c("input_snp","chrom","input_snp_pos",
		                   "proxy_snp_pos","input_snp_r2","input_snp_Dprime",
				   "input_snp_rsID","proxy_snp_rsID","input_snp_MAF",
				   "proxy_snp_MAF","input_snp_ref_allele","proxy_snp_ref_allele",
		     		   "LD_correlation_sign","input_snp_alt_allele",
				   "proxy_snp_alt_allele")]

		      #subset proxies for ones in the VCF
		      proxies.in.vcf2 <- proxy.set[proxy.set$proxy_snp_rsID %in% vcf.all$rsID,]

		      # Merge in imputation statistics
		      proxies.in.vcf <- merge(x=proxy.set, y=vcf.all,
		                             by.x="proxy_snp_rsID", by.y="rsID")
		      proxies.in.vcf2 <- proxies.in.vcf[
		                         proxies.in.vcf$input_snp_alt_allele == proxies.in.vcf$alt |
                      		         proxies.in.vcf$proxy_snp_alt_allele == proxies.in.vcf$alt,]

      	  	      # filter proxies
		      message("Selecting best  proxy variant in VCFs...")
		      proxies.in.vcf2$distance <- abs(as.numeric(proxies.in.vcf2$input_snp_pos) -
		                                      as.numeric(proxies.in.vcf2$proxy_snp_pos))
 		      proxies.filtered <- proxies.in.vcf2[proxies.in.vcf2$distance <= 
		                                          opt$proxy.distance &
						          proxies.in.vcf2$imputation_CS >=
							  opt$impute.cs &
							  proxies.in.vcf2$imputation_R2 >=
							  opt$impute.r2 &
							  proxies.in.vcf2$input_snp_r2 >=
							  opt$topld.r2 &
							  proxies.in.vcf2$input_snp_Dprime >=
							  opt$topld.dprime,]

# Select variants

proxies.top <- proxies.filtered %>%
               group_by(input_snp) %>%
	       arrange(desc(input_snp_r2),
	               desc(input_snp_Dprime),
		       desc(imputation_status),
		       desc(imputation_CS),
		       desc(imputation_R2),
		       distance) %>%
		slice_head(n=1) %>%
		as.data.frame()


# Update PRS table
message("Updating PRS weight definitions to adjust for LD and allele frequencies...")

## This will have the following columns added:
## SNP_input_ID = SNP ID as input in PRS weights table
## SNP = Updated SNP ID to proxy (if necessary)
## Adjusted weight = original weight * r * sqrt(2*MAF_input*(1-MAF_input)) / sqrt(2*MAF_proxy*(1-MAF_proxy))
## Flag: Original SNP, Proxy SNP, SNP not typed


# Edit SNPs already in VCF
weights.invcf <- weights[weights$SNP %in% prs.snps.in.vcf,]
weights.invcf$SNP_ORIG <- weights.invcf$SNP
weights.invcf$WT_ADJ <- weights.invcf$WT
weights.invcf$POS_ORIG <- weights.invcf$POS
weights.invcf$OA_ORIG <- weights.invcf$OA
weights.invcf$EA_ORIG <- weights.invcf$EA
weights.invcf$FLAG <- "Original_SNP"

# Set up missing SNPs without proxies
weights.noproxy <- weights.miss[!weights.miss$SNP %in% unique(proxies.top$input_snp),]
weights.noproxy$SNP_ORIG <- weights.noproxy$SNP
weights.noproxy$WT_ADJ <- weights.noproxy$WT
weights.noproxy$POS_ORIG <- weights.noproxy$POS
weights.noproxy$OA_ORIG <- weights.noproxy$OA
weights.noproxy$EA_ORIG <- weights.noproxy$EA
weights.noproxy$FLAG <- "SNP_not_typed"

# Set up SNPs with proxies
weights.proxy <- weights.miss[weights.miss$SNP %in% unique(proxies.top$input_snp),]
weights.proxy <- merge(x=weights.proxy, y=proxies.top, by.x="SNP", by.y="input_snp")
weights.proxy$SNP_ORIG <- weights.proxy$SNP
weights.proxy$POS_ORIG <- weights.proxy$POS
weights.proxy$OA_ORIG <- weights.proxy$OA
weights.proxy$EA_ORIG <- weights.proxy$EA
weights.proxy$FLAG <- "Proxy_SNP"

weights.proxy$WT_ADJ <- as.numeric(weights.proxy$WT) *
                        sqrt(as.numeric(weights.proxy$input_snp_r2)) *
			sqrt(2*as.numeric(weights.proxy$input_snp_MAF)*(1-as.numeric(weights.proxy$input_snp_MAF))) /
			sqrt(2*as.numeric(weights.proxy$proxy_snp_MAF)*(1-as.numeric(weights.proxy$proxy_snp_MAF)))

weights.proxy$SNP <- weights.proxy$proxy_snp_rsID
weights.proxy$POS <- weights.proxy$proxy_snp_pos

weights.proxy$EA <- ifelse(weights.proxy$EA_ORIG == weights.proxy$input_snp_alt_allele,
		           ifelse(weights.proxy$LD_correlation_sign == "+", weights.proxy$proxy_snp_alt_allele, weights.proxy$proxy_snp_ref_allele),
			   ifelse(weights.proxy$LD_correlation_sign == "+", weights.proxy$proxy_snp_ref_allele, weights.proxy$proxy_snp_alt_allele))
weights.proxy$OA <- ifelse(weights.proxy$OA_ORIG == weights.proxy$input_snp_alt_allele,
		           ifelse(weights.proxy$LD_correlation_sign == "+", weights.proxy$proxy_snp_alt_allele, weights.proxy$proxy_snp_ref_allele),
			   ifelse(weights.proxy$LD_correlation_sign == "+", weights.proxy$proxy_snp_ref_allele, weights.proxy$proxy_snp_alt_allele))

weights.proxy <- weights.proxy[,c("SNP","EA","AF","WT","CHR","POS","OA","SNP_ORIG","WT_ADJ","POS_ORIG","OA_ORIG","EA_ORIG","FLAG")]

weights.updated <- rbind(weights.invcf, weights.noproxy, weights.proxy)
} else {
# else no proxies, just pass the input SNPs and data
weights.updated <- weights[weights$SNP %in% prs.snps.in.vcf,]
weights.updated$SNP_ORIG <- weights.updated$SNP
weights.updated$WT_ADJ <- weights.updated$WT
weights.updated$POS_ORIG <- weights.updated$POS
weights.updated$OA_ORIG <- weights.updated$OA
weights.updated$EA_ORIG <- weights.updated$EA
weights.updated$FLAG <- "Original_SNP"
}


# Calc PRS scores:
## (1) Original score, exclude SNPs not in VCF (no proxies)
## (2) Original score, include proxies if possible
## (3) Adjusted score, include proxies



# Merge VCFs 
## We only need the chromosomes used in the PRS so if your PRS
## has like 2 chromosomes, consider yourself lucky!
message("Subsetting imputed VCFs for PRS SNPs by chromosome and concatenating...")

prs.chr.list <- paste0("chr",gsub("chr","",unique(weights.updated$CHR)))

library(data.table)
# Get list of VCF files to concatenate 

vcf_files <- list.files(opt$input.path, pattern="\\.dose.vcf.gz$", all.files=FALSE, full.names=TRUE, recursive=TRUE)
vcf_files <- vcf_files[grepl(paste0(opt$input.path,"/chr_([1-9]|1[0-9]|2[0-2]|X|Y|M)/"), vcf_files)]

chr_to_merge <- paste(paste0(prs.chr.list,".dose.vcf.gz"),collapse="|")
vcf_files2 <- vcf_files[grepl(chr_to_merge, vcf_files)]

vcf_files2 <- normalizePath(vcf_files2, mustWork=TRUE)

# Index VCFs if they haven't been already

for (v in vcf_files2) {
    if(!file.exists(paste0(v,".tbi"))) {
        message(paste0("Generating tabix for vcf: ", v))
        system2(command = "tabix",
               args = c("-p vcf ", v)
   	    )} else {
	    message(paste("Skipping, tabix exists for: ",v)) }
            }

# try subsetting by chromosome, then concatenating
# Time to beat is at least 3 hours, probably more

print(Sys.time())
# Iterate over VCFs and subset

snp_file <- paste0(opt$out.path,"/snp_list.txt")
writeLines(weights.updated$SNP, snp_file)
output_prefix <- sub(".*/([^/.]+)\\..*","\\1",opt$prs.file)

vcf_files2.sub <- c()
for (v in vcf_files2) {
   subset_vcf.roz <- paste0(gsub(".vcf.gz","",v), output_prefix, ".subset.vcf.gz")
   res <- system2(command = "bcftools",
                  args = c("view",
		           "-i", sprintf("ID=@%s", snp_file),
			   "-Oz",
			   "-o", subset_vcf.roz,
			   v),
	          stdout=TRUE,
		  stderr=TRUE)
   attr(res, "status") |>
       (\(s) if (!is.null(s) && s !=0)
       stop(paste(res, collapse="\n")))()

   print(Sys.time())
   res2 <- system2(command = "tabix", args=c("-p", "vcf", subset_vcf.roz), stdout=TRUE, stderr=TRUE)
   vcf_files2.sub <- c(vcf_files2.sub,subset_vcf.roz)
   print(Sys.time())
   }
#output_prefix <- sub(".*/([^/.]+)\\..*","\\1",opt$prs.file)

concat_vcf <- paste0(opt$out.path,"/",output_prefix, ".byChr.concat.vcf.gz")
print(Sys.time())
res3 <- system2(command = "bcftools", args = c("concat",
                                              "-Oz",
					      "-o",
					      concat_vcf,
					      paste(vcf_files2.sub, collapse = " ")),
					      stdout=TRUE, stderr=TRUE)


print(Sys.time())
res4 <- system2(command = "tabix", args=c("-f","-p", "vcf", concat_vcf), stdout=TRUE, stderr=TRUE)
print(Sys.time())

# Import VCF and further subset SNPs, then write out and run PLINK
dt <- vcfR::read.vcfR(concat_vcf)
vcf.annot <- as.data.frame(dt@fix)
vcf.annot$index <- rownames(vcf.annot)
snp2keep <- weights.updated[,c("SNP","OA","EA")]
names(snp2keep) <- c("ID","REF","ALT")

library(dplyr)
sort_and_combine <- function(row) {
  # Select the columns to combine (e.g., the first two columns)
  values_to_sort <- as.character(row[c("REF", "ALT")])
  # Sort the values alphabetically
  sorted_values <- sort(values_to_sort)
  # Combine them into a single string with a separator (e.g., a space)
  combined_value <- paste(sorted_values, collapse = "|")
  return(combined_value)
}

# Apply the function to each row (axis = 1) and create a new column
snp2keep$alleles_ordered <- apply(snp2keep, 1, sort_and_combine)

snp2keep <- snp2keep %>% dplyr::rowwise() %>%
                         dplyr::mutate(alleles_ordered = paste(sort(c(REF, ALT)), collapse="|")) %>%
			 dplyr::ungroup()
			 
vcf.annot <- vcf.annot %>% dplyr::rowwise() %>%
                         dplyr::mutate(alleles_ordered = paste(sort(c(REF, ALT)), collapse="|")) %>%
			 dplyr::ungroup()

vcf2keep <- merge(vcf.annot, snp2keep, by=c("ID","alleles_ordered"))
dt.sub <-dt[as.numeric(vcf2keep$index),]

# Write files for PRS calculation:

message("Generating per-sample allele dosages file with PLINK...")

## Filtered VCF file
vcf.file.for.plink <- paste0(opt$out.path,"/",output_prefix, ".forPRS.vcf.gz")
vcfR::write.vcf(dt.sub, vcf.file.for.plink)

## Allele map
allele.map <- weights.updated[,c("SNP","EA")]
allele.map.file <- paste0(opt$out.path,"/",output_prefix, ".allele_map.txt")
write.table(allele.map, allele.map.file, col.names=F, row.names=F, quote = FALSE)

## Run PLINK, get dosage format, reimport here
dosage.file <- paste0(opt$out.path,"/",output_prefix,".effect_dosage")
plink.roz <-  paste0(opt$out.path,"/",output_prefix,".roz")

cmd_vcf2plink <- system2(command = opt$plink.path,
                         args = c("--vcf", vcf.file.for.plink,
			          "--const-fid", "NOFID",
				  "--make-bed",
				  "--out", plink.roz),
		         stdout=TRUE,
			 stderr=TRUE)
			 
   attr(cmd_vcf2plink , "status") |>
       (\(s) if (!is.null(s) && s !=0)
       stop(paste(cmd_vcf2plink, collapse="\n")))()

cmd_plink2raw <- system2(command = opt$plink.path,
                         args = c("--bfile", plink.roz,
				  "--recode","A",
				  "--recode-allele",allele.map.file,
				  "--out",dosage.file),
		         stdout=TRUE,
			 stderr=TRUE)
			 
   attr(cmd_plink2raw , "status") |>
       (\(s) if (!is.null(s) && s !=0)
       stop(paste(cmd_plink2raw, collapse="\n")))()
       

# Import RAW file

message("Read allele dosage file...")

dosage  <- data.table::fread(paste0(dosage.file, ".raw"), header=T)
head(dosage)

## Calc PRS

## keep IID and SNP columns
dosage[,c("FID","PAT","MAT","SEX","PHENOTYPE")] <- list(NULL)

## convert IID to actual ID (Leandro should have code below to parse this)
dosage$sample.id <- sub("^0_[^_]+_", "", dosage$IID)

## Rename SNP columns to remove the allele at the end, leaving only the SNP ID
colnames(dosage) <-  sub("_.*$", "", colnames(dosage))

## Transpose to SAMPLE, SNP, ALLELE, DOSE
cols2long <- intersect(colnames(dosage), weights.updated$SNP)

dosage_long <- reshape(dosage,
                       direction="long",
		       varying=list(cols2long),
		       v.names="EA_count",
		       idvar="sample.id",
		       timevar="SNP",
		       times=cols2long)
		       
## merge in weights file
dosage2wt <- merge(weights.updated, dosage_long, by="SNP")

## Make calculations
message("Calculating PRSs with original weights with proxies...")
dosage2wt$PRS.orig <- dosage2wt$EA_count * dosage2wt$WT
message("Calculating PRSs with LD- and allele frequency-adjusted weights...")
dosage2wt$PRS.adj <- dosage2wt$EA_count * dosage2wt$WT_ADJ
message("Calculating PRSs with original weights, skipping proxies...")
dosage2wt$PRS.noproxy <- ifelse(dosage2wt$FLAG == "Original_SNP",
                                dosage2wt$EA_count * dosage2wt$WT,
				0)

## Sum calculations
prs.out <- dosage2wt %>%
           group_by(sample.id) %>%
	   summarise(
	       score_original = sum(PRS.orig, na.rm = TRUE),
	       score_LDadj = sum(PRS.adj, na.rm = TRUE),
	       score_noproxies = sum(PRS.noproxy, na.rm = TRUE)
	       )

alleles.tested <- length(weights.updated[weights.updated$FLAG %in% c("Original_SNP","Proxy_SNP"),]$SNP)*2
alleles.tested.np <- length(weights.updated[weights.updated$FLAG %in% c("Original_SNP"),]$SNP)*2


prs.out$score_original_norm <- prs.out$score_original / alleles.tested
prs.out$score_LDadj_norm <- prs.out$score_LDadj / alleles.tested
prs.out$score_noproxies_norm <- prs.out$score_noproxies / alleles.tested.np

## Calculate GRSs in PLINK
weights.out <-paste0(opt$out.path,"/",output_prefix,".updated_PRS_weights.txt")
write.table(weights.updated, weights.out, quote = FALSE, row.names=FALSE)

## Write output
message("Writing PRS scores and updated PRS weight file...")
prs.out <- prs.out %>%
           mutate_if(is.numeric,
	             ~round(.x, 6))

prs.out.file <- paste0(opt$out.path,"/",output_prefix,"_PRS.txt")
write.table(prs.out, prs.out.file, quote = FALSE, row.names=FALSE)

# Clean up intermediate files we don't need no mo
message("Cleaning up temporary files...")
for (o in c(vcf_files2.sub, snp_file, concat_vcf, plink.roz)) {
if (exists(quote(o))) {
if (file.exists(o)) {
  print(o)
  unlink(o)
  }} else { next }}
  

message("PRS calculated!")

