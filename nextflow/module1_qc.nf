nextflow.enable.dsl = 2


// Create a channel for handling VCF files
ch_chrom = Channel.from(1..22)
           .set { chr_ch }

// Processes

process m1_1_geno_qc_stats {
    label "apt"
    
	shell:
	'''
	mkdir -p ${params.m1_OutputPath}

	cd ${params.bin_APT}
		${params.bin_APT}/apt-geno-qc-axiom \
			--analysis-files-path ${params.res_APTAnnotations} \
			--arg-file ${params.m1_qcArgXml} \
			--cel-files ${params.m1_CelDesignFile} \
			--out-file ${params.m1_OutputPath}/QC_out_${params.gen_AnalysisName}.txt

	'''
}

process m1_2_dqc_filtering {
    label "r-small"

	shell:
	'''
    ${params.bin_Rscript} ${params.gen_ScriptsPath}/DQC_filtering.R \   ## Rename script
        --table_qc=${params.m1_OutputPath}/QC_out_${params.gen_AnalysisName}.txt \
        --CEL_files=${params.m1_CelDesignFile} \
        --dir=${params.m1_OutputPath}
	'''
}

process m1_3_genotype_step1 {
    label "apt"
	
	shell:
	'''
    ${params.bin_APT}/apt-genotype-axiom \
        --analysis-files-path ${params.res_APTAnnotations} \
        --arg-file ${params.m1_qcStep1Xml} \
        --dual-channel-normalization true \
        --out-dir ${params.m1_OutputPath}/step1 \
        --table-output false \
        --cel-files ${params.m1_OutputPath}/QC_cel_files2.txt \
        --log-file ${params.m1_OutputPath}/apt-genotype-axiom.log
	'''

process m1_4_qc_call_rate_filter {
	label "rscript"

	shell:
	'''
    ${params.bin_Rscript} ${params.gen_ScriptsPath}/QC_call_rate_filtering.R \   ## RENAME SCRIPT
        --table_qc="${params.m1_OutputPath}/QC_out_${params.gen_AnalysisName}.txt" \
        --report_GT1="${params.m1_OutputPath}/step1/AxiomGT1.report.txt" \
        --CEL_files2="${params.m1_OutputPath}/QC_cel_files2.txt" \
        --dir="${params.m1_OutputPath}" \
        --batch_report=${params.m1_SampleMetadata}
	'''
}

process m1_5_genotype_step2 {
    label "apt"
	
	shell:
	 '''
    cd ${params.bin_APT}

    ${params.bin_APT}/apt-genotype-axiom \
        --cel-files ${params.m1_OutputPath}/QC_cel_files3.txt \
        --log-file ${params.m1_OutputPath}/step2/apt-genotype-axiom.log \
        --arg-file ${params.m1_qcStep2Xml} \
        --analysis-files-path ${params.res_APTAnnotations} \
        --out-dir ${params.m1_OutputPath}/step2 \
        --dual-channel-normalization false \
        --allele-summaries true \
        --genotyping-node:snp-posteriors-output true \
        --batch-folder ${params.m1_OutputPath}/suitefiles

	'''
}

process m1_6_snpolisher {
    label "apt"
	
	shell:
	'''
    ${params.bin_APT}/ps-metrics --posterior-file ${params.m1_OutputPath}/step2/AxiomGT1.snp-posteriors.txt \
        --call-file ${params.m1_OutputPath}/step2/AxiomGT1.calls.txt \
        --summary-file  ${params.m1_OutputPath}/step2/AxiomGT1.summary.txt \
        --metrics-file ${params.m1_OutputPath}/SNPolisher/metrics.txt

    ${params.bin_APT}/ps-classification --species-type Human \
        --metrics-file ${params.m1_OutputPath}/SNPolisher/metrics.txt \
        --output-dir ${params.m1_OutputPath}/SNPolisher \
        --ps2snp-file ${params.m1_ps2SnpFile} 
	'''
}

process m1_7_cel_to_plink {
	label "apt"
	
	shell:
	'''
    ${params.bin_APT}/apt-format-result \
        --calls-file ${params.m1_OutputPath}/step2/AxiomGT1.calls.txt \
        --annotation-file ${params.m1_chipAnnotationDb} \ 
        --export-plink-file ${params.m1_OutputPath}/step2/AxiomGT1.calls \
        --export-call-format base_call
	'''
}

process m1_8_snpolisher_filter {
    label "plink"
    
	shell:
	'''
	cp ${params.m1_OutputPath}/SNPolisher/Recommended.ps ${params.m1_OutputPath}/SNPolisher/Recommended.txt
    echo -e "$(sed '1d' ${params.m1_OutputPath}/SNPolisher/Recommended.txt)\n" > ${params.m1_OutputPath}/SNPolisher/Recommended.txt
    iconv -f ISO-8859-1 -t UTF-8//TRANSLIT ${params.m1_OutputPath}/SNPolisher/Recommended.txt -o ${params.m1_OutputPath}/SNPolisher/Recommended2.txt
    cp ${params.m1_OutputPath}/SNPolisher/Recommended2.txt ${params.m1_OutputPath}/SNPolisher/Recommended.txt
    rm ${params.m1_OutputPath}/SNPolisher/Recommended2.txt

    ${params.bin_Plink19} --file ${params.m1_OutputPath}/step2/AxiomGT1.calls \
          --extract ${params.m1_OutputPath}/SNPolisher/Recommended.txt \
          --no-fid \
          --no-parents \
          --no-sex \
          --no-pheno \
          --chr-set 95 \
          --make-bed \
          --out ${params.m1_OutputPath}/step2/AxiomGT1.calls_recommended

    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/step2/AxiomGT1.calls_recommended \
          --recode \
          --tab \
          --chr-set 95 \
          --out ${params.m1_OutputPath}/step2/AxiomGT1.calls_recommended
	'''
}

process m1_9_annotate_rsid {
    label "rscript"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/Add_rsIDs.R \
            --annotation_table="${params.m1_chipAnnotationTable}" \
            --map="${params.m1_OutputPath}/step2/AxiomGT1.calls_recommended.map" \
            --dir="${params.m1_OutputPath}"
	'''
}

process m1_10_map_genomic {
	label "plink"
	
	shell:
	'''
    ${params.bin_Plink19} --map ${params.m1_OutputPath}/step2/AxiomGT1.calls_recommended.map  \
          --ped ${params.m1_OutputPath}/step2/AxiomGT1.calls_recommended.ped  \
          --allow-extra-chr \
          --chr-set 95  \
          --update-name ${params.m1_OutputPath}/RenameMAP.txt  \
          --chr 1-26 \
          --output-chr MT \
          --make-bed \
          --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids
	'''
}

process m1_11_annotate_donor_id {
    label "r-small"
	
	shell:
	'''
    cut -f 1,2 \
        ${params.m1_OutputPath}/step2/AxiomGT1.calls_recommended.ped > \
        ${params.m1_OutputPath}/step2/AxiomGT1.calls_recommendedcols1and2.txt


    ${params.bin_Rscript} ${params.gen_ScriptsPath}/Add_PIDs.R \
        --batch_report="${params.m1_SampleMetadata}" \
        --ped_file="${params.m1_OutputPath}/step2/AxiomGT1.calls_recommendedcols1and2.txt" \
        --dir="${params.m1_OutputPath}"
	'''
}

process m1_12_remove_nonbatch_data {
    label "plink"
	
	shell:
	'''
    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids \
          --keep ${m1_OutputPath}/keep.txt \
          --no-fid \
          --no-parents \
          --no-sex \
          --no-pheno \
          --make-bed \
          --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_2

    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_2 \
          --remove ${params.m1_OutputPath}/controls_removed.txt \
          --update-ids ${params.m1_OutputPath}/sampleIDs.txt \
          --make-bed \
          --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids
	'''
}

process m1_12_get_common_snps {
    label "r-small"
	
	shell:
	'''
    ${params.bin_Rscript} ${params.gen_ScriptsPath}/admixture_find_intersect_module1.R \
        --reference_file="${params.res_1000GenomesSNPReference}.bim" \
        --study_file="${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids.bim" \
        --dir="${params.m1_OutputPath}"
	'''
}

process m1_12_plink_to_vcf_first {
	label "plink"
	
	shell:
	'''
    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids \
          --noweb \
          --recode vcf \
          --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids
    '''
}

process m1_13_annotate_affyids {
    label "r-small"
	
	shell:
	'''
    ${params.bin_Rscript} ${params.gen_ScriptsPath}/affyIDs_for_VCF_conversion.R \
        --annotation_table="${params.m1_chipAnnotationTable}"  \  
        --bim_file="${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids.bim" \
        --dir="${params.m1_OutputPath}" 
	'''
}
	
process m1_14_plink_to_vcf_second {
	label "plink"
	
	shell:
	'''
    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids \
          --noweb \
          --recode vcf \
          --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18
	'''
}


process m1_15_remove_duplicate_snps {
   	label "bcftools"
	
	shell:
	'''
    ${params.bin_BCFtools} norm \
             -D ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18.vcf \
             -o ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_collapsed.vcf 
	'''
}

process m1_16_vcf_to_plink {
	label "plink"
	
	shell:
	'''
    ${params.bin_Plink20} --vcf ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_collapsed.vcf \
           --make-bed \
           --out ${params.m1_OutputPath}/ex 
	'''
}

process m1_17_18_remove_dup_snps {
	label "plink"

	shell:
	'''
    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/ex \
          --write-snplist \
          --out ${params.m1_OutputPath}/all_snps 
          
    cat ${params.m1_OutputPath}/all_snps.snplist | \
        sort | \
        uniq -d > \
        ${params.m1_OutputPath}/duplicated_snps.snplist 

    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/ex \
          --exclude ${mparams.1_OutputPath}/duplicated_snps.snplist \
          --make-bed \
          --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates

    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates \
          --update-name ${params.m1_OutputPath}/renameBIMforvcf.txt \
          --make-bed \
          --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf
	'''
}

process m1_19_get_ref_alleles {
	label "r-small"
	
	shell:
	'''
    cd ${params.gen_ScriptsPath}

    ${params.bin_Rscript} ${params.gen_ScriptsPath}/ref_alleles_for_VCF_conversion.R \
        --annotation_table="${params.m1_chipAnnotationTable}" \   
        --dir="${params.m1_OutputPath}" 
	'''
}

process m1_20_update_alleles {
    label "plink"
	
	shell:
	'''
    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf \
          --reference-allele ${params.m1_OutputPath}/refallelesforvcfconversion.txt \
          --recode vcf \
          --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf
	'''
}

process m1_21_split_vcf {
	label "plink"
	
	shell:
	'''
    for chr in {1..22};
        do ${params.bin_Plink19} --bfile $params.{m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf \
                 --chr $chr \
                 --make-bed \
                 --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr} 
        done
	'''
}

process m1_22_remove_indels {
	label "plink"
	
	shell:
	'''
    for chr in {1..22};
        do ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr} \
                 --reference-allele ${params.m1_OutputPath}/refallelesforvcfconversion.txt \
                 --snps-only no-DI \
                 --make-bed \
                 --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr}
        done
	'''
}

process m1_23_add_chr {
    label "plink"

	shell:
	'''
    for chr in {1..22};
        do ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr} \
                 --reference-allele ${params.m1_OutputPath}/refallelesforvcfconversion.txt \
                 --snps-only no-DI \
                 --output-chr chrMT \
                 --recode vcf bgz \
                 --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr}
        done
	'''
}

process m1_23_normalize_alleles {
	label "bcftools"
	
	shell:
	'''
    for chr in {1..22}; 
        do ${params.bin_BCFtools} norm \
                    --check-ref s \
                    -f ${params.res_Fasta} \
                    ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr}.vcf.gz \
                    -o ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf_AllelesOrderFixed.chr${chr}.vcf.gz
        done
	'''
}

process m1_24_sex_report {
	label "r-medium"
	
	shell:
	'''
    ${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids \
          --check-sex \
          --out ${params.m1_OutputPath}/${params.gen_AnalysisName}_sex_check

    awk '{if ($4 == 1) $4 = "male"; 
          else if ($4 == 2) $4 = "female"; 
          print $1, $2, $4, $6}' "${params.m1_OutputPath}/${params.gen_AnalysisName}_sex_check.sexcheck" > \
          "${params.m1_OutputPath}/Output_${params.gen_AnalysisName}_sex_check.txt"

    ${params.bin_Rscript} ${params.gen_ScriptsPath}/QC_sex_final_output_generator.R \
        --inferred_sex_input="${params.m1_OutputPath}/Output_${params.gen_AnalysisName}_sex_check.txt" \
        --reported_sex_input="${params.m1_ReportedSexXls}"\
        --dir=${params.m1_OutputPath} \
        --output_file="Final_Output_${params.gen_AnalysisName}_sex_check"
	'''
}


// Define workflow
workflow {
	main:
    m1_1_out = m1_1_geno_qc_stats
	m1_2_out = m1_2_dqc_filtering(m1_1_out)
	m1_3_out = m1_3_genotype_step1(m1_2_out)
	m1_4_out = m1_4_qc_call_rate_filter(m1_3_out)
	m1_5_out = m1_5_genotype_step2(m1_4_out)
	m1_6_out = m1_6_snpolisher(m1_5_out)
	m1_7_out = m1_7_cel_to_plink(m1_6_out)
	m1_8_out = m1_8_snpolisher_filter(m1_7_out)
	m1_9_out = m1_9_annotate_rsid(m1_8_out)
	m1_10_out = m1_10_map_genomic(m1_9_out)
	m1_11_out = m1_11_annotate_donor_id(m1_10_out)
	m1_12a_out = m1_12_remove_nonbatch_data(m1_11_out)
	m1_12b_out = m1_12_get_common_snps(m1_12a_out)
	m1_12c_out = m1_12_plink_to_vcf_first(m1_12b_out)
	m1_13_out = m1_13_annotate_affyids(m1_12c_out)
	m1_14_out = m1_14_plink_to_vcf_second(m1_13_out)
	m1_15_out = m1_15_remove_duplicate_snps(m1_14_out)
	m1_16_out = m1_16_vcf_to_plink(m1_15_out)
	m1_17_18_out = m1_17_18_remove_dup_snps(m1_16_out)
	m1_18_out = m1_19_get_ref_alleles(m1_17_18_out)
	m1_19_out = m1_20_update_alleles(m1_18_out)
	m1_20_out = m1_21_split_vcf(m1_19_out)
	m1_21_out = m1_22_remove_indels(m1_20_out)
	m1_22_out = m1_23_add_chr(m1_21_out)
	m1_23_out = m1_23_normalize_alleles(m1_22_out)
	m1_24_sex_report(m1_12a_out)
}