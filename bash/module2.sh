#!/bin/bash

##########################################################################
#### MODULE 2: HLA imputation
##########################################################################

## Create output path
mkdir -p ${m2_HlaOutputPath}
mkdir -p ${m2_Hla3MainOutputPath}

# 2.1.1 Impute 4-digit HLA codes

    ${bin_Snp2Hla} ${m1_OutputPath}/AxiomGT1.calls_rsids_pids ${res_Snp2HlaReference} ${m2_HlaOutputPath}/${gen_AnalysisName} plink 2000 1000

# 2.2.1 Retrieve HLA codes

    ${bin_Rscript} ${gen_ScriptsPath}/HLA_result_retriever.R \
        --phased_data="${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.phased" \
        --HLAs_vector=${m2_HlaCodes} \
        --gprobs_file="${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.gprobs" \
        --dir="${m2_HlaOutputPath}" \
        --output_file="HLA_4D_${gen_AnalysisName}"

# 2.3.1 Three main HLA types

    ${bin_Rscript} ${gen_ScriptsPath}/HLA_three_main_genotypes.R \
        --vcf_file="${m1_OutputPath}/AxiomGT1.calls_rsids_pids.vcf" \
        --dir=${m2_Hla3MainOutputPath} \
        --output_file_1="HLA_DR_main_results_${gen_AnalysisName}"

