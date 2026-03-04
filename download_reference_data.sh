# Master paths
    gen_InstallationPath=/orange/brusko/jrbnewman/UFDIchip_git
    gen_EnvironmentPath=/blue/brusko/jrbnewman/conda/envs/UFDIchip

    export PATH=${gen_EnvironmentPath}:$PATH

    gen_ScriptsPath=${gen_InstallationPath}/R
    gen_ResourcesPath=${gen_InstallationPath}/resources

##########################################################################
#### PRE-WORKFLOW: Download reference data
##########################################################################

## Software
    bin_Plink20=${gen_EnvironmentPath}/bin/plink2
    gen_ResourcesPath=${gen_EnvironmentPath}/resources

    gen_ResourcesPath=${gen_InstallationPath}/resources
    mkdir -p ${gen_ResourcesPath}


## Prepare 1000 Genomes reference data for ADMIXTURE (Module 3)
## Download from PLINK 2.0 website or use below
## This is the GRCh38/hg38 version of 1000 Genomes
## SNP IDs are coded as chromosome:position:ref:alt and not rsID 

    res_1000GenomesAdmixtureReferencePath=${gen_ResourcesPath}/ADMIXTURE_reference_1000genomes_hg38 
    mkdir -p ${res_1000GenomesAdmixtureReferencePath}

    res_1000GenomesAdmixtureReference=${res_1000GenomesAdmixtureReferencePath}/all_hg38

    curl -L -o ${res_1000GenomesAdmixtureReference}.pgen.zst https://www.dropbox.com/s/e5n8yr4n7y91fyp/all_hg38.pgen.zst?dl=1
    curl -L -o ${res_1000GenomesAdmixtureReference}.pvar.zst https://www.dropbox.com/s/cy46f1c8yutd1h4/all_hg38.pvar.zst?dl=1
    curl -L -o ${res_1000GenomesAdmixtureReference}.psam https://www.dropbox.com/scl/fi/u5udzzaibgyvxzfnjcvjc/hg38_corrected.psam?rlkey=oecjnk4vmbhc8b1p202l0ih4x&dl=1

    curl -L -o ${res_1000GenomesAdmixtureReferencePath}/deg2_hg38.king.cutoff.out.id https://www.dropbox.com/s/129gx0gl2v7ndg6/deg2_hg38.king.cutoff.out.id?dl=1

    ${bin_Plink20} --zst-decompress ${res_1000GenomesAdmixtureReference}.pgen.zst > ${res_1000GenomesAdmixtureReference}.pgen
    ${bin_Plink20} --zst-decompress ${res_1000GenomesAdmixtureReference}.pvar.zst > ${res_1000GenomesAdmixtureReference}.pvar
    ${bin_Plink20} --pfile ${res_1000GenomesAdmixtureReference} \
                   --max-alleles 2 \
                   --allow-extra-chr \
                   --chr 1-22 \
                   --keep-allele-order \
                   --make-bed \
                   --out ${res_1000GenomesAdmixtureReference}

## Prepare 1000 Genomes reference data for identifying common SNPs with test data (Module 1)
## Download from PLINK 2.0 website or use below
## This is the GRCh37/hg19 version of 1000 Genomes phase 3 and is used for IDing
## common SNPs between 1000 Genomes and test data based on rsID as the GRCh38/hg38 version
## above is not coded on rsID

    res_1000GenomesSNPReferencePath=${gen_ResourcesPath}/1000genomes_phase3
    mkdir -p ${res_1000GenomesSNPReferencePath}

    res_1000GenomesSNPReference=${res_1000GenomesSNPReferencePath}/all_phase3
    curl -L -o ${res_1000GenomesSNPReference}.pgen.zst https://www.dropbox.com/s/y6ytfoybz48dc0u/all_phase3.pgen.zst?dl=1
    curl -L -o ${res_1000GenomesSNPReference}.pvar.zst https://www.dropbox.com/s/odlexvo8fummcvt/all_phase3.pvar.zst?dl=1
    curl -L -o ${res_1000GenomesSNPReference}.psam https://www.dropbox.com/scl/fi/haqvrumpuzfutklstazwk/phase3_corrected.psam?rlkey=0yyifzj2fb863ddbmsv4jkeq6&dl=1

    curl -L -o ${res_1000GenomesSNPReferencePath}/deg2_phase3.king.cutoff.out.id https://www.dropbox.com/s/zj8d14vv9mp6x3c/deg2_phase3.king.cutoff.out.id?dl=1

    ${bin_Plink20} --zst-decompress ${res_1000GenomesSNPReference}.pgen.zst > ${res_1000GenomesSNPReference}.pgen
    ${bin_Plink20} --zst-decompress ${res_1000GenomesSNPReference}.pvar.zst > ${res_1000GenomesSNPReference}.pvar

    ${bin_Plink20} --pfile ${res_1000GenomesSNPReference} \
                   --max-alleles 2 \
                   --allow-extra-chr \
                   --chr 1-22 \
                   --keep-allele-order \
                   --make-bed \
                   --out ${res_1000GenomesSNPReference}

## Download reference FASTA file
    res_Fasta=${gen_ResourcesPath}/GRCh38_full_analysis_set_plus_decoy_hla.fa

    curl -L -o ${res_Fasta}.zst https://www.dropbox.com/s/xyggouv3tnamh0j/GRCh38_full_analysis_set_plus_decoy_hla.fa.zst?dl=1
    ${bin_Plink20} --zst-decompress ${res_Fasta}.zst > ${res_Fasta}

