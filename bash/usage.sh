#!/bin/bash
usage() {
    cat <<EOF
Usage: $0 [options]

General options:
  --config FILE                            Config file (bash-style KEY=VALUE)]
  --run-module1                            Execute Module 1 - QC and processing				
  --run-module2                            Execute Module 2 - HLA
  --run-module3                            Execute Module 3 - Ancestry, kinship
  --run-module4                            Execute Module 4 - Polygenic Risk Score
  -h, --help                               Show help
  --analysis-name NAME		               Name of analysis run
  --environment-path PATH                  Path to environment (e.g. base Linux binary path, or conda environment path)
  --install-path PATH                      Path to base folder containing workflow scripts
  --resources-path PATH                    Path to resources folder
  --scripts-path PATH                      Path to R scriptsm used in workflow

Binaries: 
  --bcftools-binary BINARY                 Path to BCFtools binary
  --plink19-binary BINARY                  Path to PLINK v1.9 binary
  --plink20-binary BINARY                  Path to PLINK v2.0 binary
  --r42-binary-path BINARY                 Path to R (v4.2+) binary
  --rscript-binary BINARY                  Path to Rscript interactive script executor
  --apt-binary-path PATH                   Path containing Analysis Power Tools (APT) binaries
  --snp2hla-binary-path BINARY             Path to SNP2HLA.csh binary
  --python38-binary BINARY                 Path to Python (v3.8+) binary
  --admixture-binary BINARY                Path to ADMIXTURE binary
  --king-binary BINARY                     Path to KING binary
  --hla-toolkit-binary-path PATH           Base path to HLA Toolkit files
  --topld-binary BINARY                    Path to Top-LD API binary

Module 1 parameters:
  --qc-outpath PATH                        Path to Module 1 output
  --cel-design-file FILE                   Path to CEL design file (list of CEL files to process with full path) 
  --sample-metadata FILE                   Path to sample metadata file
  --reported-sex FILE                      Path to tab-separated file or Excel file containing reported sex information

  --apt-annotations-path PATH              Path to Analysis Power Tools annotations for SNP genotyping chip
  --qc-args-xml FILE                       APT arguments XML file 
  --qc-step1-xml FILE                      APT genotyping step 1 XML file
  --qc-step2-xml FILE                      APT genotyping step 2 XML file
  --apt-annotation-db FILE                 APT annotations DB file
  --apt-annotation-table FILE              APT annotations CSV table
  --ps2snp FILE                            Probeset-to-SNP file for ch
  --fasta FILE                             Path to full genome sequence FASTA file

  --1000genomes-reference-basename FILE    Base name of 1000 Genomes reference panel
  --1000genomes-reference-path PATH        Path to folder containing 1000 Genomes reference panel

  
Module 2 parameters:
  --hla-outpath PATH                       Path to Module 2 output (Full HLA imputation)
  --hla-3main-outpath PATH                 Path to Module 2 output for 3 main type 1 diabetes HLA-DR types

  --hla-codes NAME                         Comma-separated list of HLA loci to impute
  --snp2hla-reference FILE                 SNP2HLA reference panel
  
Module 3 parameters:
  --admixture-outpath PATH                 Path to Module 3 population inference output
  --kinship-outpath PATH                   Path to Module 3 kinship estimation output

  --admixture-reference-basename FILE      Base name of ADMIXTURE reference panel
  --admixture-reference-path PATH          Path to folder containg ADMIXTURE reference panel
  --admixture-reference-metadata FILE      ADMIXTURE reference panel metadata
  --admixture-reference-relatedness FILE   ADMIXTURE reference panel relatedness metrics

  --report-templates-path PATH             Path to folder containing admixture/kinship report templates

Module 4 parameters:
  --imputed-data PATH                      Path to TOPMed-imputed genotyping data
  
  --run-t1d-grs1                           If present, calculate the 30-SNP T1D GRS1
  --t1d-grs1-model FILE                    Path to 30-SNP T1D GRS1 model file
  --t1d-grs1-ranges FILE                   Path to chromosomal ranges for 30-SNP T1D GRS1
  --t1d-grs1-allele-codes FILE             Path to allele codes for 30-SNP T1D GRS1
  --t1d-grs1-outpath PATH                  Path to 30-SNP T1D GRS1 output

  --run-t1d-grs2                           If present, calculate the 67-SNP T1D GRS2
  --t1d-grs2-model FILE                    Path to 67-SNP T1D GRS2 model file
  --t1d-grs2-ranges FILE                   Path to chromosomal ranges for 67-SNP T1D GRS2
  --t1d-grs2-allele-codes FILE             Path to allele codes for 67-SNP T1D GRS2
  --t1d-grs2-outpath PATH                  Path to 67-SNP T1D GRS2 output

  --run-t1d-aa-grs                         If present, calculate the 7-SNP T1D AA-GRS
  --t1d-aagrs-model FILE                   Path to 7-SNP T1D AA-GRS model file
  --t1d-aagrs-ranges FILE                  Path to chromosomal ranges for 7-SNP T1D AA-GRS
  --t1d-aagrs-allele-codes FILE            Path to allele codes for 7-SNP T1D AA-GRS
  --t1d-aagrs-snp-ids FILE                 Path to SNP IDs for 7-SNP T1D AA-GRS
  --t1d-aagrs-outpath PATH                 Path to 7-SNP T1D AA-GRS output
  
  --run-custom-prs                         If present, calculate a custom PRS
  --custom-prs-name NAME                   Name of custom polygenic risk score
  --custom-prs-model FILE                  Path to PRS model file
  --reference-population NAME              TOPMed reference population for fetching proxy SNPs
                                           Options: AFR, AMR, EAS, EUR, SAS
  --max-proxy-distance INTEGER             Maximum distance between proxy and query SNPs (nt, default: 100000) 
  --min-proxy-r2 NUMERICAL                 Minimum genotype correlation (R2) between proxy and query SNPs (0 - 1, default: 0.8)
  --min-proxy-dprime NUMERICAL             Minimum D-prime between proxy and query SNPs (0 - 1, default: 0.8)
  --min-proxy-maf NUMERICAL                Minimum minor allele frequency of proxies (0 - 1, default: 0.05)
  --min-imputation-cs NUMERICAL            Minimum imputation AVG_CS (0 - 1, default: 0.95)
  --min-imputation-r2 NUMERICAL            Minimum imputation AVG_R2 (0 - 1, default: 0.95)
  --custom-prs-outpath PATH                Path to custom PRS output

EOF
}