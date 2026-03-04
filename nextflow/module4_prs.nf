nextflow.enable.dsl = 2

// Processes

process m4_1_convert_topmed_vcf_to_plink {
    label "plink"
	
	shell:
	'''
	for chr in {1..22}; do \
	    cd ${params.gen_TopmedImputedDataPath}/chr_${chr}
	    ${params.bin_Plink20} --vcf ${params.gen_TopmedImputedDataPath}/chr_${chr}/chr${chr}.dose.vcf.gz \
	               --make-bed \
	               --out ${params.gen_TopmedImputedDataPath}/chr_${chr}/chr${chr}
	    cd ${params.gen_TopmedImputedDataPath}
	    done
	'''
}

process m4_2_t1d_grs1_subset {
    label "plink"
	
	shell:
	'''
	mkdir -p ${params.m4_T1DGrs1OutputPath}

	for chr in {1..22}; do \
		cd ${params.gen_TopmedImputedDataPath}/chr_${chr}
		${params.bin_Plink19} --bfile ${params.gen_TopmedImputedDataPath}/chr${chr} \
				   --chr $chr \
				   --extract range ${params.m4_T1DGrs1Ranges} \
				   --make-bed \
				   --out ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}
		cd ${params.gen_TopmedImputedDataPath}
		done
	'''
}

process m4_3_t1d_grs1_mergelist {
	label "r-small"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/merge_list_creator_firstList.R \
		--input_dir="${params.m4_T1DGrs1OutputPath}" \
		--dir="${params.m4_T1DGrs1OutputPath}"
	'''
}

process m4_4_t1d_grs_remove_dup {
	label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DGrs1OutputPath}

	for chr in 1 2 6 7 12 14 15 16 20; do
	${params.bin_Plink20} --bfile ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr} \
	   --rm-dup force-first \
	   --make-bed \
	   --out ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}_2
	done

	${params.bin_Plink19} --bfile ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr16_2 \
		--exclude-snp rs1283864751 \
		--make-bed \
		--out ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr16_2

	for chr in 4 10 11 18 19 21 22; do
		cp ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}.bed ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}_2.bed
		cp ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}.bim ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}_2.bim
		cp ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}.fam ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}_2.fam
	done
	'''
}

process m4_5_t1d_grs1_mergelist2 {
	label "r-small"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/merge_list_creator_secondList.R \
		--input_dir=${params.m4_T1DGrs1OutputPath} \
		--dir=${params.m4_T1DGrs1OutputPath}
	'''
}

process m4_6_t1d_grs1_merge {
    label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DGrs1OutputPath}

	${params.bin_Plink19} --bfile ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr1_2 \
		--merge-list ${params.m4_T1DGrs1OutputPath}/template_to_mergeFor_2.txt \
		--make-bed \
		--out ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids
	'''
}

process m4_7_t1d_grs1_hla {
	label "python"
	
	shell:
	'''
	cd ${params.bin_HLAToolkit}
	
	${params.bin_Python38} ${params.bin_HLAToolkit}/1_plink2call.py \
		--bfile ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids \
		--mapping ${params.bin_HLAToolkit}/Tools/Snps/TOPMED/T1DGRS30_1000G_mapping.txt \
		--rank ${params.bin_HLAToolkit}/Tools/Reference/HLADQ_USAEuropean_Klitz.txt

	${params.bin_Python38} ${params.bin_HLAToolkit}/2_cat2scores.py \
		--cat ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical.txt \
		--score ${params.bin_HLAToolkit}/Tools/Scores/T1DGRS30_allele_scores.txt

	mv ${params.bin_HLAToolkit}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical_Scored.txt \
		${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical_Scored.txt
	'''
}

process m4_8_t1d_grs1_recode_nonhla {
	label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DGrs1OutputPath}

	${params.bin_Plink19} --bfile ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids \
		--recode-allele ${params.m4_T1DGrs1AlleleCodes} \
		--recodeA \
		--out ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_additive
	'''
}

process m4_9_t1d_grs1_final_output {
    label "r-small"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/GRS1_final_output.R \
		--additive_table="${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_additive.raw" \
		--model="${params.m4_T1DGrs1Model}" \
		--hla_GRS="${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical_Scored.txt" \
		--dir="${params.m4_T1DGrs1OutputPath}"
	'''
}

process m4_10_t1d_grs1_output_alleles {
    label "r-small"
	
	shell:
	'''
	${params.bin_Plink19} --bfile ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids \
		--recode vcf \
		--out ${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids

	${params.bin_Rscript} ${params.gen_ScriptsPath}/case_id_vs_SNP_alleles_generator.R \
		--vcf_file="${params.m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids.vcf" \
		--dir="${params.m4_T1DGrs1OutputPath}" --output_file_1="CaseID_vs_SNP_alleles_${params.gen_AnalysisName}"
	'''
}

process m4_11_t1d_grs2_subset {
    label "plink"
	
	shell:
	'''
	mkdir -p ${params.m4_T1DGrs2OutputPath}
	
	for chr in {1..22}; do \
		cd ${params.gen_TopmedImputedDataPath}/chr_${chr}
		${params.bin_Plink19} --bfile ${params.gen_TopmedImputedDataPath}/chr${chr} \
			--chr $chr \
			--extract range ${params.m4_T1DGrs2Ranges} \
			--make-bed \
			--out ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_chr${chr}
		cd ${params.gen_TopmedImputedDataPath}
	done
	'''
}

process m4_12_t1d_grs2_mergelist {
	label "r-small"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/merge_list_creator_firstList.R \
		--input_dir=${params.m4_T1DGrs2OutputPath} \
		--dir=${params.m4_T1DGrs2OutputPath}
	'''
}

process m4_13_t1d_grs2_merge {
    label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DGrs2OutputPath}
	
	${params.bin_Plink19} --bfile ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_chr1 \
		--merge-list ${params.m4_T1DGrs2OutputPath}/template_to_merge.txt \
		--make-bed \
		--out ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr
	'''
}


process m4_14_t1d_grs2_drop_snps {
	label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DGrs2OutputPath}
	
	${params.bin_Plink19} --bfile ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr \
		--exclude-snp rs1283864751 \
		--make-bed \
		--out ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic
	'''
}

process m4_15_t1d_grs2_hla {
    label "python"
	
	shell:
	'''
	cd ${params.bin_HLAToolkit}
	
	${params.bin_Python38} ${params.bin_HLAToolkit}/1_plink2call.py \
		--bfile ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic \
		--mapping ${params.bin_HLAToolkit}/Tools/Snps/TOPMED/T1DGRS67_TOPMED_R3_rs4713588_mapping.txt \
		--rank ${params.bin_HLAToolkit}/Tools/Reference/HLADQ_USAEuropean_Klitz.txt
		
	${params.bin_Python38} ${params.bin_HLAToolkit}/2_cat2scores.py \
		--cat ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_Categorical.txt \
		--score ${params.bin_HLAToolkit}/Tools/Scores/T1DGRS67_allele_scores.txt
		
	mv ${params.bin_HLAToolkit}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_Categorical_Scored.txt \
		${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_Categorical_Scored.txt
	'''
}

process m4_16_t1d_grs2_nonhla {
	label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DGrs2OutputPath}
	
	${params.bin_Plink19} --bfile ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic \
		--recode-allele ${params.m4_T1DGrs2AlleleCodes} \
		--recodeA \
		--out ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_additive
	'''
}

process m4_17_t1d_grs2_final_output {
	label "r-small"

	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/GRS2_final_output.R \
		--additive_table="${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_additive.raw" \
		--model="${params.m4_T1DGrs2Model}" \
		--hla_GRS="${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_Categorical_Scored.txt" \
		--dir=${params.m4_T1DGrs2OutputPath}
	'''
}

process m4_18_t1d_grs2_output_alleles {
	label "r-small"
	
	shell:
	'''
	${params.bin_Plink19} --bfile ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic \
		--recode vcf \
		--out ${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic
   
	${params.bin_Rscript} ${params.gen_ScriptsPath}/case_id_vs_SNP_alleles_generator.R \
		--vcf_file="${params.m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic.vcf" \
		--dir="${params.m4_T1DGrs2OutputPath}" \
		--output_file_1="CaseID_vs_SNP_alleles_${params.gen_AnalysisName}"
	'''
}

process m4_19_t1d_aagrs_subset {
	label "plink"
	
	shell:
	'''
	mkdir -p ${params.m4_T1DAAGrsOutputPath}

	for chr in {1..22}; do \
	cd ${params.gen_TopmedImputedDataPath}/chr_${chr}
	${params.bin_Plink19} --bfile ${params.gen_TopmedImputedDataPath}/chr${chr} \
		   --chr $chr \
		   --extract range ${params.m4_T1DAAGrsRanges} \
		   --make-bed \
		   --out ${params.m4_T1DGrs2OutputPath}/TOPMed_AAGRS_GRCh38_chr${chr}
	cd ${params.gen_TopmedImputedDataPath}
	done
	'''
}

process m4_20_t1d_aagrs_mergelist {
	label "r-small"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/merge_list_creator_firstList.R \
		--input_dir="${params.m4_T1DAAGrsOutputPath}" \
		--dir="${params.m4_T1DAAGrsOutputPath}"
	'''
}

process m4_21_t1d_aagrs_merge {
	label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DAAGrsOutputPath}

	${params.bin_Plink19} --bfile ${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_chr6 \
	   --merge-list ${params.m4_T1DAAGrsOutputPath}/template_to_merge.txt \
	   --make-bed \
	   --out ${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr
	'''
}

process m4_22_t1d_aagrs_rename_snps {
    label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DAAGrsOutputPath}

	${params.bin_Plink19} --bfile ${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr \
	   --update-name ${params.m4_T1DAAGrsSnpIds} \
	   --freq \
	   --make-bed \
	   --out ${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids
	'''
}
	
process m4_23_t1d_aagrs_recode {
    label "plink"
	
	shell:
	'''
	cd ${params.m4_T1DAAGrsOutputPath}

	${params.bin_Plink19} --bfile ${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids \
	   --recode-allele ${params.m4_T1DAAGrsAlleleCodes} \
	   --recodeA \
	   --out ${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids_additive
	'''
}

process m4_24_t1d_aagrs_final_output {
    label "r-small"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/AA_GRS_final_output.R \
		--additive_table="${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids_additive.raw" \
		--model="${params.m4_T1DAAGrsModel}" \
		--dir="${params.m4_T1DAAGrsOutputPath}"
	'''
}

process m4_25_t1d_aagrs_output_alleles {
    label "r-small"
	
	shell:
	'''
	${params.bin_Plink19} --bfile ${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids \
		--recode vcf \
		--out ${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids

	${params.bin_Rscript} ${params.gen_ScriptsPath}/case_id_vs_SNP_alleles_generator.R \
		--vcf_file="${params.m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids.vcf" \
		--dir="${params.m4_T1DAAGrsOutputPath}" \
		--output_file_1="CaseID_vs_SNP_alleles_${params.gen_AnalysisName}"
	'''
}

process m4_26_custom_prs {
	label "custom-prs"
	
	shell:
	'''
	mkdir -p ${params.m4_customPrsOutputPath}

	${params.bin_Rscript} ${params.gen_ScriptsPath}/custom_PRS_calculation.R \
		--input-path ${params.gen_TopmedImputedDataPath} \
		--prs-file ${params.m4_customPrsModel} \
		--topld-path ${params.bin_TopLd} \
		--plink-path ${params.bin_Plink19} \
		--bcftools-path ${params.bin_BCFtools} \
		--topld-pop ${params.m4_customPrsProxyReferencePopulation} \
		--topld-r2 ${params.m4_customPrsMinProxyR2} \
		--topld-dprime ${params.m4_customPrsMinProxyDprime) \
		--topld-maf ${params.m4_customPrsMinProxyMAF} \
		--out-path ${params.m4_customPrsOutputPath}/${params.m4_customPrsName} \
		--proxy-distance ${params.m4_customPrsMaxProxyDistance} \
		--imputation-cs ${params.m4_customPrsMinImputeAvgCS} \
		--imputation-r2 ${params.m4_customPrsMinImputeAvgR2}
	'''
}


// Define workflow
workflow {
	m4_1_out = m4_1_convert_topmed_vcf_to_plink()
	
	if (params.m4_runT1DGrs1) {
		m4_2_out = m4_2_t1d_grs1_subset(m4_1_out)
		m4_3_out = m4_3_t1d_grs1_mergelist(m4_2_out)
		m4_4_out = m4_4_t1d_grs_remove_dup(m4_3_out)
		m4_5_out = m4_5_t1d_grs1_mergelist2(m4_4_out)
		m4_6_out = m4_6_t1d_grs1_merge(m4_5_out)
		m4_7_out = m4_7_t1d_grs1_hla(m4_6_out)
		m4_8_out = m4_8_t1d_grs1_recode_nonhla(m4_7_out)
		m4_9_out = m4_9_t1d_grs1_final_output(m4_8_out)
		m4_10_t1d_grs1_output_alleles()
	}

	if (params.m4_runT1DGrs2) {
		m4_11_out = m4_11_t1d_grs2_subset(m4_1_out)
		m4_12_out = m4_12_t1d_grs2_mergelist(m4_11_out)
		m4_13_out = m4_13_t1d_grs2_merge(m4_12_out)
		m4_14_out = m4_14_t1d_grs2_drop_snps(m4_13_out)
		m4_15_out = m4_15_t1d_grs2_hla(m4_14_out)
		m4_16_out = m4_16_t1d_grs2_nonhla(m4_15_out)
		m4_17_out = m4_17_t1d_grs2_final_output(m4_16_out)
		m4_18_t1d_grs2_output_alleles()
	}
	

	if (params.m4_runT1DAAGrs) {
		m4_19_out = m4_19_t1d_aagrs_subset(m4_1_out)
		m4_20_out = m4_20_t1d_aagrs_mergelist(m4_19_out)
		m4_21_out = m4_21_t1d_aagrs_merge(m4_20_out)
		m4_22_out = m4_22_t1d_aagrs_rename_snps(m4_21_out)
		m4_23_out = m4_23_t1d_aagrs_recode(m4_22_out)
		m4_24_out = m4_24_t1d_aagrs_final_output(m4_23_out)
		m4_25_t1d_aagrs_output_alleles(m4_24_out)
	}

	if (params.m4_runCustomPrs) {
		m4_26_custom_prs(m4_1_out)
	}
	
}