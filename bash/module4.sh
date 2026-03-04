#!/bin/bash
##########################################################################
#### MODULE 4: polygenic risk score calculations
##########################################################################

###### Prepare imputed data

# 4.1.1 Convert imputed VCFs to PLINK binary data

	for chr in {1..22}; do \
	    cd ${g_TopmedImputedDataPath}/chr_${chr}
	    ${bin_Plink20} --vcf ${g_TopmedImputedDataPath}/chr_${chr}/chr${chr}.dose.vcf.gz \
	               --make-bed \
	               --out ${g_TopmedImputedDataPath}/chr_${chr}/chr${chr}
	    cd ${g_TopmedImputedDataPath}
	    done

	
###### T1D-GRS1 30-SNP PRS
	if [ "$m4_runT1DGrs1" == "true" ]; then
		mkdir -p ${m4_T1DGrs1OutputPath}

		# 4.2.1 Subset T1D GRS1 SNPs

			for chr in {1..22}; do \
				cd ${g_TopmedImputedDataPath}/chr_${chr}
				${bin_Plink19} --bfile ${g_TopmedImputedDataPath}/chr${chr} \
						   --chr $chr \
						   --extract range ${m4_T1DGrs1Ranges} \
						   --make-bed \
						   --out ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}
				cd ${g_TopmedImputedDataPath}
				done

		# 4.3.1 Create list of files for merging

			${bin_Rscript} ${gen_ScriptsPath}/merge_list_creator_firstList.R \
				--input_dir="${m4_T1DGrs1OutputPath}" \
				--dir="${m4_T1DGrs1OutputPath}"
			

		# 4.4.1 Remove duplicate SNPs per chromosome

			cd ${m4_T1DGrs1OutputPath}
			
			for chr in 1 2 6 7 12 14 15 16 20; do
				${bin_Plink20} --bfile ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr} \
						   --rm-dup force-first \
						   --make-bed \
						   --out ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}_2
			done

		# 4.4.2 Drop rs1283864751 from chr6

			${bin_Plink19} --bfile ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr16_2 \
					   --exclude-snp rs1283864751 \
					   --make-bed \
					   --out ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr16_2


		# 4.4.3 Copy remaining chromosome data

			for chr in 4 10 11 18 19 21 22; do
				cp ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}.bed ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}_2.bed
				cp ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}.bim ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}_2.bim
				cp ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}.fam ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr${chr}_2.fam
			done

		# 4.5.1 Create list of files for merging

			${bin_Rscript} ${gen_ScriptsPath}/merge_list_creator_secondList.R \
				--input_dir=${m4_T1DGrs1OutputPath} \
				--dir=${m4_T1DGrs1OutputPath}

		# 4.6.1 Merge GRS1 data

			cd ${m4_T1DGrs1OutputPath}
			
			${bin_Plink19} --bfile ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_chr1_2 \
					   --merge-list ${m4_T1DGrs1OutputPath}/template_to_mergeFor_2.txt \
					   --make-bed \
					   --out ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids

		# 4.7.1 GRS1 HLA allele calls
			cd ${bin_HLAToolkit}
			${bin_Python38} ${bin_HLAToolkit}/1_plink2call.py \
				--bfile ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids \
				--mapping ${bin_HLAToolkit}/Tools/Snps/TOPMED/T1DGRS30_1000G_mapping.txt \
				--rank ${bin_HLAToolkit}/Tools/Reference/HLADQ_USAEuropean_Klitz.txt



		# 4.7.2 GRS1 HLA scores
			${bin_Python38} ${bin_HLAToolkit}/2_cat2scores.py \
				--cat ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical.txt \
				--score ${bin_HLAToolkit}/Tools/Scores/T1DGRS30_allele_scores.txt

			mv ${bin_HLAToolkit}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical_Scored.txt \
			   ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical_Scored.txt

		# 4.8.1 GRS1 recode non-HLA alleles

			cd ${m4_T1DGrs1OutputPath}

			${bin_Plink19} --bfile ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids \
					   --recode-allele ${m4_T1DGrs1AlleleCodes} \
					   --recodeA \
					   --out ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_additive


		# 4.9.1 GRS1 final output

			${bin_Rscript} ${gen_ScriptsPath}/GRS1_final_output.R \
				--additive_table="${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_additive.raw" \
				--model="${m4_T1DGrs1Model}" \
				--hla_GRS="${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids_Categorical_Scored.txt" \
				--dir="${m4_T1DGrs1OutputPath}"


		# 4.10.1 Convert to VCF

			${bin_Plink19} --bfile ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids \
					   --recode vcf \
					   --out ${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids

		# 4.10.2 GRS1 caseID SNP alleles

			${bin_Rscript} ${gen_ScriptsPath}/case_id_vs_SNP_alleles_generator.R \
				--vcf_file="${m4_T1DGrs1OutputPath}/TOPMed_GRS1_GRCh38_ALL_chr_No_multiallelic_rsids.vcf" \
				--dir="${m4_T1DGrs1OutputPath}" --output_file_1="CaseID_vs_SNP_alleles_${gen_AnalysisName}"
	fi



###### T1D-GRS2 67-SNP PRS
	if [ "$m4_runT1DGrs2" == "true" ]; then
		mkdir -p ${m4_T1DGrs2OutputPath}

		# 4.11.1 Subset T1D GRS2 SNPs

			for chr in {1..22}; do \
				cd ${g_TopmedImputedDataPath}/chr_${chr}
				${bin_Plink19} --bfile ${g_TopmedImputedDataPath}/chr${chr} \
						   --chr $chr \
						   --extract range ${m4_T1DGrs2Ranges} \
						   --make-bed \
						   --out ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_chr${chr}
				cd ${g_TopmedImputedDataPath}
				done



		# 4.12.1 Create list of files for merging

			${bin_Rscript} ${gen_ScriptsPath}/merge_list_creator_firstList.R \
				--input_dir=${m4_T1DGrs2OutputPath} \
				--dir=${m4_T1DGrs2OutputPath}

		# 4.13.1 Merge GRS2 data

			cd ${m4_T1DGrs2OutputPath}
			${bin_Plink19} --bfile ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_chr1 \
					   --merge-list ${m4_T1DGrs2OutputPath}/template_to_merge.txt \
					   --make-bed \
					   --out ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr


		# 4.14.1 Drop multiallelic SNP

			cd ${m4_T1DGrs2OutputPath}
			${bin_Plink19} --bfile ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr \
					   --exclude-snp rs1283864751 \
					   --make-bed \
					   --out ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic


		# 4.15.1 GRS2 HLA allele calls

			cd ${bin_HLAToolkit}
			${bin_Python38} ${bin_HLAToolkit}/1_plink2call.py \
				--bfile ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic \
				--mapping ${bin_HLAToolkit}/Tools/Snps/TOPMED/T1DGRS67_TOPMED_R3_rs4713588_mapping.txt \
				--rank ${bin_HLAToolkit}/Tools/Reference/HLADQ_USAEuropean_Klitz.txt


		# 4.15.2 GRS2 HLA scores
			${bin_Python38} ${bin_HLAToolkit}/2_cat2scores.py \
				--cat ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_Categorical.txt \
				--score ${bin_HLAToolkit}/Tools/Scores/T1DGRS67_allele_scores.txt

			mv ${bin_HLAToolkit}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_Categorical_Scored.txt \
			   ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_Categorical_Scored.txt

		# 4.16.1 GRS2 recode non-HLA alleles

			cd ${m4_T1DGrs2OutputPath}
			${bin_Plink19} --bfile ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic \
					   --recode-allele ${m4_T1DGrs2AlleleCodes} \
					   --recodeA \
					   --out ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_additive

		# 4.17.1 GRS2 final ouput

			${bin_Rscript} ${gen_ScriptsPath}/GRS2_final_output.R \
				--additive_table="${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_additive.raw" \
				--model="${m4_T1DGrs2Model}" \
				--hla_GRS="${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic_Categorical_Scored.txt" \
				--dir=${m4_T1DGrs2OutputPath}

		# 4.18.1 Convert to VCF

			${bin_Plink19} --bfile ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic \
					   --recode vcf \
					   --out ${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic
					   
		# 4.18.2 GRS2 caseID SNP alleles

			${bin_Rscript} ${gen_ScriptsPath}/case_id_vs_SNP_alleles_generator.R \
				--vcf_file="${m4_T1DGrs2OutputPath}/TOPMed_GRS2_GRCh38_ALL_chr_No_multiallelic.vcf" \
				--dir="${m4_T1DGrs2OutputPath}" \
				--output_file_1="CaseID_vs_SNP_alleles_${gen_AnalysisName}"
	
	fi

###### T1D-AA-GRS 6-SNP PRS
	if [ "$m4_runT1DAAGrs" == "true" ]; then
		mkdir -p ${m4_T1DAAGrsOutputPath}

		# 4.19.1 Subset T1D AA-GRS SNPs

			for chr in {1..22}; do \
				cd ${g_TopmedImputedDataPath}/chr_${chr}
				${bin_Plink19} --bfile ${g_TopmedImputedDataPath}/chr${chr} \
						   --chr $chr \
						   --extract range ${m4_T1DAAGrsRanges} \
						   --make-bed \
						   --out ${m4_T1DGrs2OutputPath}/TOPMed_AAGRS_GRCh38_chr${chr}
				cd ${g_TopmedImputedDataPath}
				done

		# 4.20.1 Create list of files for merging

			${bin_Rscript} ${gen_ScriptsPath}/merge_list_creator_firstList.R \
				--input_dir="${m4_T1DAAGrsOutputPath}" \
				--dir="${m4_T1DAAGrsOutputPath}"

		# 4.21.1 Merge AA-GRS data

			cd ${m4_T1DAAGrsOutputPath}

			${bin_Plink19} --bfile ${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_chr6 \
					   --merge-list ${m4_T1DAAGrsOutputPath}/template_to_merge.txt \
					   --make-bed \
					   --out ${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr
				  
		# 4.22.1 Rename SNPs to rsIDs

			cd ${m4_T1DAAGrsOutputPath}

			${bin_Plink19} --bfile ${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr \
					   --update-name ${m4_T1DAAGrsSnpIds} \
					   --freq \
					   --make-bed \
					   --out ${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids
			
		# 4.23.1 Recode alleles


			cd ${m4_T1DAAGrsOutputPath}

			${bin_Plink19} --bfile ${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids \
					   --recode-allele ${m4_T1DAAGrsAlleleCodes} \
					   --recodeA \
					   --out ${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids_additive

		# 4.24.1 AA-GRS final ouput

			${bin_Rscript} ${gen_ScriptsPath}/AA_GRS_final_output.R \
				--additive_table="${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids_additive.raw" \
				--model="${m4_T1DAAGrsModel}" \
				--dir="${m4_T1DAAGrsOutputPath}"


		# 4.25.1 Convert to VCF

			${bin_Plink19} --bfile ${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids \
					   --recode vcf \
					   --out ${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids

		# 4.26.1 AA-GRS caseID SNP alleles

			${bin_Rscript} ${gen_ScriptsPath}/case_id_vs_SNP_alleles_generator.R \
				--vcf_file="${m4_T1DAAGrsOutputPath}/TOPMed_AAGRS_GRCh38_ALL_chr_No_multiallelic_rsids.vcf" \
				--dir="${m4_T1DAAGrsOutputPath}" \
				--output_file_1="CaseID_vs_SNP_alleles_${gen_AnalysisName}"
	fi

###### Custom PRS
	if [ "$m4_runCustomPrs" == "true" ]; then
		mkdir -p ${m4_customPrsOutputPath}

		# 4.27.1-8 Calculate custom PRS (all-in-one script)

			${bin_Rscript} ${gen_ScriptsPath}/custom_PRS_calculation.R \
				--input-path ${g_TopmedImputedDataPath} \
				--prs-file ${m4_customPrsModel} \
				--topld-path ${bin_TopLd} \
				--plink-path ${bin_Plink19} \
				--bcftools-path ${bin_BCFtools} \
				--topld-pop ${m4_customPrsProxyReferencePopulation} \
				--topld-r2 ${m4_customPrsMinProxyR2} \
				--topld-dprime ${m4_customPrsMinProxyDprime) \
				--topld-maf ${m4_customPrsMinProxyMAF} \
				--out-path ${m4_customPrsOutputPath}/${m4_customPrsName} \
				--proxy-distance ${m4_customPrsMaxProxyDistance} \
				--imputation-cs ${m4_customPrsMinImputeAvgCS} \
				--imputation-r2 ${m4_customPrsMinImputeAvgR2}
	
	fi
	

