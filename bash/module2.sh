#!/bin/bash

##########################################################################
#### MODULE 2: HLA imputation
##########################################################################

## Create output path
mkdir -p ${m2_HlaOutputPath}
mkdir -p ${m2_Hla3MainOutputPath}

# 2.1.1 Impute 4-digit HLA codes

    ${bin_Snp2Hla} ${m1_OutputPath}/AxiomGT1.calls_rsids_pids ${res_Snp2HlaReference} ${m2_HlaOutputPath}/${gen_AnalysisName} plink 128000 1000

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


    if [[ "${gen_runCleanUp}" == "true" ]]; then
        if [[ -e "${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.phased" ]]; then rm "${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.phased"; fi
        if [[ -e "${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.gprobs" ]]; then rm "${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.gprobs"; fi
        if [[ -e "${m2_HlaOutputPath}/${gen_AnalysisName}.bed" ]]; then rm "${m2_HlaOutputPath}/${gen_AnalysisName}.bed"; fi
        if [[ -e "${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.log" ]]; then rm "${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.log"; fi
        if [[ -e "${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.r2" ]]; then rm "${m2_HlaOutputPath}/${gen_AnalysisName}.bgl.r2"; fi
        if [[ -e "${m2_HlaOutputPath}/${gen_AnalysisName}.bim" ]]; then rm "${m2_HlaOutputPath}/${gen_AnalysisName}.bim"; fi
        if [[ -e "${m2_HlaOutputPath}/${gen_AnalysisName}.fam" ]]; then rm "${m2_HlaOutputPath}/${gen_AnalysisName}.fam"; fi
        if [[ -e "${m2_HlaOutputPath}/${gen_AnalysisName}.nosex" ]]; then rm "${m2_HlaOutputPath}/${gen_AnalysisName}.nosex"; fi
    fi


echo "Module 2 complete!"


