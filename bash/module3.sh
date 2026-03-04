#!/bin/bash
##########################################################################
#### MODULE 3: ancestry inference and kinship estimation
##########################################################################

## Create output path
mkdir -p ${m3_AdxmixtureOutputPath}
mkdir -p ${m3_KinshipOutputPath}

# 3.1.1 Subset common SNPs

	cd ${m3_AdxmixtureOutputPath}
	${bin_Rscript} ${gen_ScriptsPath}/admixture_find_intersect_module3.R \
	    --reference_file=${res_1000GenomesAdmixtureReference}.bim \
	    --study_file=${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates.bim \
	    --dir=${m3_AdxmixtureOutputPath}

# 3.2.1 Rename array data

	${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates \
	           --update-name ${m3_AdxmixtureOutputPath}/rename_study_map.txt \
	           --keep-allele-order \
	           --make-bed \
	           --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_1000G_namingconvention

# 3.2.2 Subset array data

	${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_1000G_namingconvention \
	           --extract ${m3_AdxmixtureOutputPath}/intersection.txt \
	           --keep-allele-order \
	           --make-bed \
	           --out ${m3_AdxmixtureOutputPath}/UFDI_keep1000G

# 3.2.3 Rename reference data

	${bin_Plink19} --bfile ${res_1000GenomesAdmixtureReference} \
	           --extract ${m3_AdxmixtureOutputPath}/intersection_for_reference.txt \
	           --keep-allele-order \
	           --make-bed \
	           --out ${m3_AdxmixtureOutputPath}/1000G_keepUFDI

# 3.2.4 Subset reference data

	${bin_Plink19} --bfile ${m3_AdxmixtureOutputPath}/1000G_keepUFDI \
	           --update-name ${m3_AdxmixtureOutputPath}/rename_reference_map.txt \
	           --keep-allele-order \
	           --make-bed \
	           --out ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_v2


# 3.3.1 Merge subset data
	cd ${m3_AdxmixtureOutputPath}
	${bin_Plink19} --bfile ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_v2 \
	           --bmerge ${m3_AdxmixtureOutputPath}/UFDI_keep1000G \
	           --keep-allele-order \
	           --make-bed \
	           --out ${m3_AdxmixtureOutputPath}/UFDI_1000G_merge
	           
# 3.3.2 Linkage disequilibrium (LD)-based pruning

	${bin_Plink19} --bfile ${m3_AdxmixtureOutputPath}/UFDI_1000G_merge \
	           --indep-pairwise 50 10 0.1 \
	           --out ${m3_AdxmixtureOutputPath}/plink

# 3.3.3 Extract pruned SNPs from chip data

	${bin_Plink19} --bfile UFDI_1000G_merge \
	           --extract ${m3_AdxmixtureOutputPath}/plink.prune.in \
	           --keep-allele-order \
	           --make-bed \
	           --out ${m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned

# 3.3.4 Extract pruned SNPs from 1000 Genomes data

	${bin_Plink19} --bfile ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_v2 \
	           --extract ${m3_AdxmixtureOutputPath}/plink.prune.in \
	           --keep-allele-order \
	           --make-bed \
	           --out ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned

# 3.4.1 Drop related individuals from 1000 Genomes reference

	${bin_Plink20} --bfile ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned \
	           --remove ${res_1000GenomesRelatedness} \
	           --keep-allele-order \
	           --make-bed \
	           --out ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated

# 3.5.1 Verify SNP lists match

    diff -s ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned.bim ${m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.bim
     
# 3.6.1 Build unsupervised admixture model

    ${bin_Admixture} ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated.bed 5

# 3.6.2 Copy learn allele frequencies

    cp ${m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated.5.P ${m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.5.P.in

# 3.6.3 Run admixture projection

    ${bin_Admixture} -P ${m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.bed 5

# 3.7.1 Kinship estimation

    ${bin_King} -b ${m3_AdxmixtureOutputPath}/UFDI_keep1000G.bed --related --degree 4

# 3.8.1 Generate kinship report

    ${bin_Rscript} ${gen_ScriptsPath}/kinship_report.R \
       --king_study_file="${m3_AdxmixtureOutputPath}/king.kin" \
       --output_file="Kinship_report_${gen_AnalysisName}" \
       --input_dir=${res_ReportTemplates} \
       --output_dir=${m3_KinshipOutputPath} \
       --output_type="html"


# 3.9.1 Generate ancestry report
    ${bin_Rscript} ${gen_ScriptsPath}/ancestry_report.R \
        --reference_metadata="${res_1000GenomesMetadata}" \
        --reference_file="${m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated.5.Q" \
        --reference_fam_file="${m3_AdxmixtureOutputPath}/1000G_keepUFDI_pruned_unrelated.fam" \
        --study_file="${m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.5.Q" \
        --king_study_file="${m3_AdxmixtureOutputPath}/king.kin" \
        --fam_study_file="${m3_AdxmixtureOutputPath}/UFDI_1000G_merge_pruned.fam" \
        --output_file="New_ancestry_report_${gen_AnalysisName}" \
        --input_dir="${res_ReportTemplates}" \
        --output_dir="${m3_AdxmixtureOutputPath}"\
        --output_type="html"
