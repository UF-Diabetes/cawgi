nextflow.enable.dsl = 2

// Processes

process m2_1_impute_hla_codes {
    label "snp2hla"
   
    shell:
    '''
    mkdir -p ${params.m2_HlaOutputPath}
	mkdir -p ${params.m2_Hla3MainOutputPath}

    ${params.bin_Snp2Hla} ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids ${params.res_Snp2HlaReference} ${params.m2_HlaOutputPath}/${params.gen_AnalysisName} plink 2000 1000
	'''
}

process m2_2_retrieve_hla_codes {
	label "r-small"
	
	shell:
	'''
    ${params.bin_Rscript} ${params.gen_ScriptsPath}/HLA_result_retriever.R \
        --phased_data="${params.m2_HlaOutputPath}/${params.gen_AnalysisName}.bgl.phased" \
        --HLAs_vector=${params.m2_HlaCodes} \
        --gprobs_file="${params.m2_HlaOutputPath}/${params.gen_AnalysisName}.bgl.gprobs" \
        --dir="${params.m2_HlaOutputPath}" \
        --output_file="HLA_4D_${params.gen_AnalysisName}"
	'''
}

process m2_3_three_main_hla {
    label "r-small"
	
	shell:
	'''
    ${params.bin_Rscript} ${params.gen_ScriptsPath}/HLA_three_main_genotypes.R \
        --vcf_file="${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids.vcf" \
        --dir=${params.m2_Hla3MainOutputPath} \
        --output_file_1="HLA_DR_main_results_${params.gen_AnalysisName}"
	'''
}



// Define workflow
workflow {
	main:
    m2_1_out = m2_1_impute_hla_codes()
    m2_2_out = m2_2_retrieve_hla_codes(m2_1_out)	
    m2_3_three_main_hla(m2_2_out)
}