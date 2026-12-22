#!/bin/bash
usage() {
    cat <<EOF
Usage: $0 [options]

General options:
  --config <parameter file>                           Config file (bash-style KEY=VALUE)]
  --run-module1                                       Execute Module 1 - QC and processing				
  --run-module2                                       Execute Module 2 - HLA
  --run-module3                                       Execute Module 3 - ancestry and kinship
  --run-module4                                       Execute Module 4 - polygenic risk scores
  -h, --help                                  	      Show help
  --analysis-name <value>	  	              Name of analysis run
  --environment-path <path to folder>                 Path to environment (e.g. base Linux binary
                                                        path, or conda environment path)
  --install-path <path to folder>                     Path to base folder containing workflow scripts
  --resources-path <path to folder>                   Path to resources folder
  --scripts-path <path to folder>                     Path to R scriptsm used in workflow

Binaries:  
  --bcftools-binary <path to binary>                  Path to BCFtools binary
  --plink19-binary <path to binary>                   Path to PLINK v1.9 binary
  --plink20-binary <path to binary>                   Path to PLINK v2.0 binary
  --r42-binary-path <path to folder>                  Path to R (v4.2+) binary
  --rscript-binary <path to binary>                   Path to Rscript interactive script executor
  --apt-binary-path <path to binary>                  Path containing Analysis Power Tools (APT)
                                                        binaries
  --snp2hla-binary-path <path to binary>              Path to SNP2HLA.csh binary
  --python38-binary <path to binary>                  Path to Python (v3.8+) binary
  --admixture-binary <path to binary>                 Path to ADMIXTURE binary
  --king-binary <path to binary>                      Path to KING binary
  --hla-toolkit-binary-path <path to folder>          Base path to HLA Toolkit files
  --topld-binary <path to binary>                     Path to Top-LD API binary

Module 1 parameters:
  --qc-outpath <path to folder>                       Path to Module 1 output
  --cel-design-file <file name>                       Path to CEL design file (list of CEL files to
                                                        process with full path) 
  --sample-metadata <file name>                       Path to sample metadata file
  --reported-sex <file name>                          Path to tab-separated file or Excel file 
                                                        containing reported sex information

  --apt-annotations-path <path to folder>             Path to Analysis Power Tools (APT) annotations 
                                                        for SNP genotyping chip
  --qc-args-xml <file name>                           APT arguments XML file 
  --qc-step1-xml <file name>                          APT genotyping step 1 XML file
  --qc-step2-xml <file name>                          APT genotyping step 2 XML file
  --apt-annotation-db <file name>                     APT annotations DB file
  --apt-annotation-table <file name>                  APT annotations CSV table
  --ps2snp <file name>                                Probeset-to-SNP file for chip
  --fasta <file name>                                 Path to full genome sequence FASTA file

  --1000genomes-reference-basename <file basename>    Base name of 1000 Genomes reference panel
  --1000genomes-reference-path <path to folder>       Path to folder containing 1000 Genomes 
                                                        reference panel

  
Module 2 parameters:
  --hla-outpath <path to folder>                      Path to Module 2 output (Full HLA imputation)
  --hla-3main-outpath <path to folder>                Path to Module 2 output for 3 main type 1 
                                                        diabetes HLA-DR types

  --hla-codes <value>                                 Comma-separated list of HLA loci to impute
  --snp2hla-reference <file name>                     SNP2HLA reference panel
  
Module 3 parameters:
  --admixture-outpath <path to folder>                Path to Module 3 population inference output
  --kinship-outpath <path to folder>                  Path to Module 3 kinship estimation output

  --admixture-reference-basename <file basename>      Base name of ADMIXTURE reference panel
  --admixture-reference-path <path to folder>         Path to folder containg ADMIXTURE reference panel
  --admixture-reference-metadata <file name>          ADMIXTURE reference panel metadata
  --admixture-reference-relatedness <file name>       ADMIXTURE reference panel relatedness metrics

  --report-templates-path <path to folder>            Path to folder containing admixture/kinship report
                                                        templates

Module 4 parameters:
  --imputed-data <path to folder>                     Path to TOPMed-imputed genotyping data
  
  --run-t1d-grs1                                      If present, calculate the 30-SNP T1D GRS1
                                                        (Oram et al, 2016, Diabetes Care)
     --t1d-grs1-model <file name>                     Path to 30-SNP T1D GRS1 model file
     --t1d-grs1-ranges <file name>                    Path to chromosomal ranges for 30-SNP T1D GRS1
     --t1d-grs1-allele-codes <file name>              Path to allele codes for 30-SNP T1D GRS1
     --t1d-grs1-outpath <path to folder>              Path to 30-SNP T1D GRS1 output

  --run-t1d-grs2                                      If present, calculate the 67-SNP T1D GRS2
                                                        (Sharp et al, 2019, Diabetes Care)
     --t1d-grs2-model <file name>                     Path to 67-SNP T1D GRS2 model file
     --t1d-grs2-ranges <file name>                    Path to chromosomal ranges for 67-SNP T1D GRS2
     --t1d-grs2-allele-codes <file name>              Path to allele codes for 67-SNP T1D GRS2
     --t1d-grs2-outpath <path to folder>              Path to 67-SNP T1D GRS2 output

  --run-t1d-aa-grs                                    If present, calculate the 7-SNP T1D AA-GRS
                                                        (Onengut-Gumuscu et al, 2019, Diabetes Care)
     --t1d-aagrs-model <file name>                    Path to 7-SNP T1D AA-GRS model file
     --t1d-aagrs-ranges <file name>                   Path to chromosomal ranges for 7-SNP T1D AA-GRS
     --t1d-aagrs-allele-codes <file name>             Path to allele codes for 7-SNP T1D AA-GRS
     --t1d-aagrs-snp-ids <file name>                  Path to SNP IDs for 7-SNP T1D AA-GRS
     --t1d-aagrs-outpath <path to folder>             Path to 7-SNP T1D AA-GRS output
  
  --run-custom-prs                                    If present, calculate a custom PRS
     --custom-prs-name <value>                        Name of custom polygenic risk score
     --custom-prs-model <file name>                   Path to PRS model file
     --reference-population <value>                   TOPMed reference population for fetching proxy SNPs
                                                      Options: "AFR", "AMR", "EAS", "EUR", "SAS"
     --max-proxy-distance <value>                     Maximum distance between proxy and query SNPs
                                                        (nt, default: 100000) 
     --min-proxy-r2 <value>                           Minimum genotype correlation (R2) between proxy and 
                                                        query SNPs (0 - 1, default: 0.9)
     --min-proxy-dprime <value>                       Minimum D-prime between proxy and query SNPs 
                                                        (0 - 1, default: 0.9)
     --min-proxy-maf <value>                          Minimum minor allele frequency of proxies 
                                                        (0 - 1, default: 0.05)
     --min-imputation-cs <value>                      Minimum imputation AVG_CS (0 - 1, default: 0.9)
     --min-imputation-r2 <value>                      Minimum imputation AVG_R2 (0 - 1, default: 0.9)
     --custom-prs-outpath <path to folder>            Path to custom PRS output

EOF
}
