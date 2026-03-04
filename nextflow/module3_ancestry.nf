nextflow.enable.dsl = 2

// Processes

process m3_1_subset_common_snps {
	label "r-small"
	
	shell:
	'''
	cd ${params.m3_AdxmixtureOutputPath}
	${params.bin_Rscript} ${params.gen_ScriptsPath}/admixture_find_intersect_module3.R \
	    --reference_file=${params.res_1000GenomesAdmixtureReference}.bim \
	    --study_file=${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates.bim \
	    --dir=${params.m3_AdxmixtureOutputPath}
	'''
}

process m3_2_rename_and_subset {
    label "plink"
	
	shell:
	'''
	${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates \
	           --update-name ${params.m3_AdxmixtureOutputPath}/rename_study_map.txt \
	           --keep-allele-order \
	           --make-bed \
	           --out ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_1000G_namingconvention

	${params.bin_Plink19} --bfile ${params.m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_1000G_namingconvention \
	           --extract ${params.m3_AdxmixtureOutputPath}/intersection.txt \
	           --keep-allele-order \
	           --make-bed \
	           --out ${params.m3_AdxmixtureOutputPath}/UFDI_keep1000G

	${params.bin_Plink19} --bfile ${params.res_1000GenomesAdmixtureReference} \
	           --extract ${params.m3_AdxmixtureOutputPath}/intersection_for_reference.txt \
	           --keep-allele-order \
	           --make-bed \
	           --out ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI

	${params.bin_Plink19} --bfile ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI \
	           --update-name ${params.m3_AdxmixtureOutputPath}/rename_reference_map.txt \
	           --keep-allele-order \
	           --make-bed \
	           --out ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_v2
	'''
}

process m3_3_merge_and_prune {
	label "plink"
	
	shell:
	'''
	cd ${params.m3_AdxmixtureOutputPath}
	${params.bin_Plink19} --bfile ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_v2 \
	           --bmerge ${params.m3_AdxmixtureOutputPath}/UFDI_keep1000G \
	           --keep-allele-order \
	           --make-bed \
	           --out ${params.m3_AdxmixtureOutputPath}/UFDI_1000G_merge
	           
	${params.bin_Plink19} --bfile ${params.m3_AdxmixtureOutputPath}/UFDI_1000G_merge \
	           --indep-pairwise 50 10 0.1 \
	           --out ${params.m3_AdxmixtureOutputPath}/plink

	${params.bin_Plink19} --bfile UFDI_1000G_merge \
	           --extract ${params.m3_AdxmixtureOutputPath}/plink.prune.in \
	           --keep-allele-order \
	           --make-bed \
	           --out ${params.m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned

	${params.bin_Plink19} --bfile ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_v2 \
	           --extract ${params.m3_AdxmixtureOutputPath}/plink.prune.in \
	           --keep-allele-order \
	           --make-bed \
	           --out ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned
	'''
}

process m3_4_5_drop_related_ref {
	label "plink"
	
	shell:
	'''
	${params.bin_Plink20} --bfile ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned \
	           --remove ${params.res_1000GenomesRelatedness} \
	           --keep-allele-order \
	           --make-bed \
	           --out ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated

	diff -s ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned.bim ${params.m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.bim
	'''
}

process m3_6_run_admixture_model {
    label "admixture"
	
	shell:
	'''
	${params.bin_Admixture} ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated.bed 5

    cp ${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated.5.P ${params.m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.5.P.in

    ${params.bin_Admixture} -P ${params.m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.bed 5
	'''
}

process m3_7_kinship {
	label "king"
	
	shell:
	'''
	${params.bin_King} -b ${params.m3_AdxmixtureOutputPath}/UFDI_keep1000G.bed --related --degree 4
	'''
}
	
process m3_8_kinship_report {
    label "r-small"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/kinship_report.R \
       --king_study_file="${params.m3_AdxmixtureOutputPath}/king.kin" \
       --output_file="Kinship_report_${params.gen_AnalysisName}" \
       --input_dir=${params.res_ReportTemplates} \
       --output_dir=${params.m3_KinshipOutputPath} \
       --output_type="html"
	'''
}
	
process m3_9_ancestry_report {
    label "r-small"
	
	shell:
	'''
	${params.bin_Rscript} ${params.gen_ScriptsPath}/ancestry_report.R \
        --reference_metadata="${params.res_1000GenomesMetadata}" \
        --reference_file="${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated.5.Q" \
        --reference_fam_file="${params.m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated.fam" \
        --study_file="${params.m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.5.Q" \
        --king_study_file="${params.m3_AdxmixtureOutputPath}/king.kin" \
        --fam_study_file="${params.m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.fam" \
        --output_file="New_ancestry_report_${params.gen_AnalysisName}" \
        --input_dir="${params.res_ReportTemplates}" \
        --output_dir="${params.m3_AdxmixtureOutputPath}"\
        --output_type="html"
	'''
}

// Define workflow
workflow {
	main:
    m3_1_out = m3_1_subset_common_snps()
	m3_2_out = m3_2_rename_and_subset(m3_1_out)
	m3_3_out = m3_3_merge_and_prune(m3_2_out)
	m3_4_5_out = m3_4_5_drop_related_ref(m3_3_out)
	m3_6_out = m3_6_run_admixture_model(m3_4_5_out)
	m3_7_out = m3_7_kinship(m3_6_out)
	m3_8_kinship_report(m3_7_out)
	m3_9_ancestry_report(m3_7_out)
}