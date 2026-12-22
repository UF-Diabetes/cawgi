#!/bin/bash
##########################################################################
#### MODULE 1: quality control and data processing
##########################################################################
## Create output path
mkdir -p ${m1_OutputPath}

# 1.1.1 Generate genotyping QC statistics

cd ${bin_APT}
    ${bin_APT}/apt-geno-qc-axiom \
        --analysis-files-path ${res_APTAnnotations} \
        --arg-file ${m1_qcArgXml} \
        --cel-files ${m1_CelDesignFile} \
        --out-file ${m1_OutputPath}/QC_out_${gen_AnalysisName}.txt

# 1.2.1 Dish QC filtering

   
    ${bin_Rscript} ${gen_ScriptsPath}/DQC_filtering.R \
        --table_qc=${m1_OutputPath}/QC_out_${gen_AnalysisName}.txt \
        --CEL_files=${m1_CelDesignFile} \
        --dir=${m1_OutputPath}

# 1.3.1 Generate sample call rates

    ${bin_APT}/apt-genotype-axiom \
        --analysis-files-path ${res_APTAnnotations} \
        --arg-file ${m1_qcStep1Xml} \
        --dual-channel-normalization true \
        --out-dir ${m1_OutputPath}/step1 \
        --table-output false \
        --cel-files ${m1_OutputPath}/QC_cel_files2.txt \
        --log-file ${m1_OutputPath}/apt-genotype-axiom.log

# 1.4.1 QC call rate filter

    ${bin_Rscript} ${gen_ScriptsPath}/QC_call_rate_filtering.R \
        --table_qc="${m1_OutputPath}/QC_out_${gen_AnalysisName}.txt" \
        --report_GT1="${m1_OutputPath}/step1/AxiomGT1.report.txt" \
        --CEL_files2="${m1_OutputPath}/QC_cel_files2.txt" \
        --dir="${m1_OutputPath}" \
        --batch_report=${m1_SampleMetadata}

# 1.5.1 Genotype samples 

    cd ${bin_APT}

    ${bin_APT}/apt-genotype-axiom \
        --cel-files ${m1_OutputPath}/QC_cel_files3.txt \
        --log-file ${m1_OutputPath}/step2/apt-genotype-axiom.log \
        --arg-file ${m1_qcStep2Xml} \
        --analysis-files-path ${res_APTAnnotations} \
        --out-dir ${m1_OutputPath}/step2 \
        --dual-channel-normalization false \
        --allele-summaries true \
        --genotyping-node:snp-posteriors-output true \
        --batch-folder ${m1_OutputPath}/suitefiles


# 1.6.1 SNPolisher metrics

    ${bin_APT}/ps-metrics --posterior-file ${m1_OutputPath}/step2/AxiomGT1.snp-posteriors.txt \
        --call-file ${m1_OutputPath}/step2/AxiomGT1.calls.txt \
        --summary-file  ${m1_OutputPath}/step2/AxiomGT1.summary.txt \
        --metrics-file ${m1_OutputPath}/SNPolisher/metrics.txt

# 1.6.2 SNPolisher classification

    ${bin_APT}/ps-classification --species-type Human \
        --metrics-file ${m1_OutputPath}/SNPolisher/metrics.txt \
        --output-dir ${m1_OutputPath}/SNPolisher \
        --ps2snp-file ${m1_ps2SnpFile} ## might need to specify this as a variable

# 1.7.1 Convert to PLINK

    ${bin_APT}/apt-format-result \
        --calls-file ${m1_OutputPath}/step2/AxiomGT1.calls.txt \
        --annotation-file ${m1_chipAnnotationDb} \
        --export-plink-file ${m1_OutputPath}/step2/AxiomGT1.calls \
        --export-call-format base_call

# 1.8.1 Filter SNPolisher

    cp ${m1_OutputPath}/SNPolisher/Recommended.ps ${m1_OutputPath}/SNPolisher/Recommended.txt

    echo -e "$(sed '1d' ${m1_OutputPath}/SNPolisher/Recommended.txt)\n" > ${m1_OutputPath}/SNPolisher/Recommended.txt
    iconv -f ISO-8859-1 -t UTF-8//TRANSLIT ${m1_OutputPath}/SNPolisher/Recommended.txt -o ${m1_OutputPath}/SNPolisher/Recommended2.txt
    cp ${m1_OutputPath}/SNPolisher/Recommended2.txt ${m1_OutputPath}/SNPolisher/Recommended.txt
    rm ${m1_OutputPath}/SNPolisher/Recommended2.txt

    ${bin_Plink19} --file ${m1_OutputPath}/step2/AxiomGT1.calls \
          --extract ${m1_OutputPath}/SNPolisher/Recommended.txt \
          --no-fid \
          --no-parents \
          --no-sex \
          --no-pheno \
          --chr-set 95 \
          --make-bed \
          --out ${m1_OutputPath}/step2/AxiomGT1.calls_recommended

    ${bin_Plink19} --bfile ${m1_OutputPath}/step2/AxiomGT1.calls_recommended \
          --recode \
          --tab \
          --chr-set 95 \
          --out ${m1_OutputPath}/step2/AxiomGT1.calls_recommended

# 1.9.1	Annotate rsID

    ${bin_Rscript} ${gen_ScriptsPath}/Add_rsIDs.R \
            --annotation_table="${m1_chipAnnotationTable}" \
            --map="${m1_OutputPath}/step2/AxiomGT1.calls_recommended.map" \
            --dir="${m1_OutputPath}"

# 1.10.1	Map genomic positions

    ${bin_Plink19} --map ${m1_OutputPath}/step2/AxiomGT1.calls_recommended.map  \
          --ped ${m1_OutputPath}/step2/AxiomGT1.calls_recommended.ped  \
          --allow-extra-chr \
          --chr-set 95  \
          --update-name ${m1_OutputPath}/RenameMAP.txt  \
          --chr 1-26 \
          --output-chr MT \
          --make-bed \
          --out ${m1_OutputPath}/AxiomGT1.calls_rsids

# 1.11.1	Annotate donor IDs
    cut -f 1,2 \
        ${m1_OutputPath}/step2/AxiomGT1.calls_recommended.ped > \
        ${m1_OutputPath}/step2/AxiomGT1.calls_recommendedcols1and2.txt


    ${bin_Rscript} ${gen_ScriptsPath}/Add_PIDs.R \
        --batch_report="${m1_SampleMetadata}" \
        --ped_file="${m1_OutputPath}/step2/AxiomGT1.calls_recommendedcols1and2.txt" \
        --dir="${m1_OutputPath}"


# 1.12.1 and 1.12.2 Remove non-batch data

    ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids \
          --keep ${m1_OutputPath}/keep.txt \
          --no-fid \
          --no-parents \
          --no-sex \
          --no-pheno \
          --make-bed \
          --out ${m1_OutputPath}/AxiomGT1.calls_rsids_2

    ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_2 \
          --remove ${m1_OutputPath}/controls_removed.txt \
          --update-ids ${m1_OutputPath}/sampleIDs.txt \
          --make-bed \
          --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids

# 1.12.3	Get common SNPs

    ${bin_Rscript} ${gen_ScriptsPath}/admixture_find_intersect_module1.R \
        --reference_file="${res_1000GenomesSNPReference}.bim" \
        --study_file="${m1_OutputPath}/AxiomGT1.calls_rsids_pids.bim" \
        --dir="${m1_OutputPath}"

# 1.12.4	Transform to VCF

    ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids \
          --noweb \
          --recode vcf \
          --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids
          
    ## Output is input for the three main HLA genotypes

# 1.13.1	Annotate rsID

    ${bin_Rscript} ${gen_ScriptsPath}/affyIDs_for_VCF_conversion.R \
        --annotation_table="${m1_chipAnnotationTable}"  \
        --bim_file="${m1_OutputPath}/AxiomGT1.calls_rsids_pids.bim" \
        --dir="${m1_OutputPath}" 

# 1.14.1	Generate VCF via PLINK

    ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids \
          --noweb \
          --recode vcf \
          --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18

# 1.15.1	Remove duplicates

    ${bin_BCFtools} norm \
             -D ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18.vcf \
             -o ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_collapsed.vcf 

# 1.16.1	Convert to PLINK format

    
    ${bin_Plink20} --vcf ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_collapsed.vcf \
		   --impute-sex \
           --make-bed \
           --out ${m1_OutputPath}/ex 


# 1.17.1, 1.17.2, 1.18.1 Remove duplicate SNPs

    ${bin_Plink19} --bfile ${m1_OutputPath}/ex \
          --write-snplist \
          --out ${m1_OutputPath}/all_snps 
          
    cat ${m1_OutputPath}/all_snps.snplist | \
        sort | \
        uniq -d > \
        ${m1_OutputPath}/duplicated_snps.snplist 

    ${bin_Plink19} --bfile ${m1_OutputPath}/ex \
          --exclude ${m1_OutputPath}/duplicated_snps.snplist \
          --make-bed \
          --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates

    ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates \
          --update-name ${m1_OutputPath}/renameBIMforvcf.txt \
          --make-bed \
          --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf

# 1.19.1	Get reference alleles

    cd ${gen_ScriptsPath}

    ${bin_Rscript} ${gen_ScriptsPath}/ref_alleles_for_VCF_conversion.R \
        --annotation_table="${m1_chipAnnotationTable}" \
        --dir="${m1_OutputPath}" 


# 1.20.1	Update alleles

    ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf \
          --reference-allele ${m1_OutputPath}/refallelesforvcfconversion.txt \
          --recode vcf \
          --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf

# 1.21.1	Split VCF by chromosome

    for chr in {1..22};
        do ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf \
                 --chr $chr \
                 --make-bed \
                 --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr} 
        done


# 1.22.1	Remove indels

    for chr in {1..22};
        do ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr} \
                 --reference-allele ${m1_OutputPath}/refallelesforvcfconversion.txt \
                 --snps-only no-DI \
                 --make-bed \
                 --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr}
        done

# 1.23.1	Add "chr" to chromosome names

    for chr in {1..22};
        do ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr} \
                 --reference-allele ${m1_OutputPath}/refallelesforvcfconversion.txt \
                 --snps-only no-DI \
                 --output-chr chrMT \
                 --recode vcf bgz \
                 --out ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr}
        done

# 1.23.2	Normalize alleles

     for chr in {1..22}; 
         do ${bin_BCFtools} norm \
                     --check-ref s \
                     -f ${res_Fasta} \
                     ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf.chr${chr}.vcf.gz \
                     -o ${m1_OutputPath}/AxiomGT1.calls_rsids_pids_step18_no_duplicates_forvcf_AllelesOrderFixed.chr${chr}.vcf.gz
         done

    ## Output is input for TOPMed imputation

# 1.24.1	Sex check

    ${bin_Plink19} --bfile ${m1_OutputPath}/AxiomGT1.calls_rsids_pids \
          --check-sex \
          --out ${m1_OutputPath}/${gen_AnalysisName}_sex_check


# 1.24.2	Create sex check report

    awk '{if ($4 == 1) $4 = "male"; 
          else if ($4 == 2) $4 = "female"; 
          print $1, $2, $4, $6}' "${m1_OutputPath}/${gen_AnalysisName}_sex_check.sexcheck" > \
          "${m1_OutputPath}/Output_${gen_AnalysisName}_sex_check.txt"

    ${bin_Rscript} ${gen_ScriptsPath}/QC_sex_final_output_generator.R \
        --inferred_sex_input="${m1_OutputPath}/Output_${gen_AnalysisName}_sex_check.txt" \
        --reported_sex_input="${m1_ReportedSexXls}"\
        --dir=${m1_OutputPath} \
        --output_file="Final_Output_${gen_AnalysisName}_sex_check"


# Run clean up
    if [[ "${gen_runCleanUp}" == "true" ]]; then
        mkdir -p ${m1_OutputPath}/roz
	mkdir -p ${m1_OutputPath}/toz/step1
	mkdir -p ${m1_OutputPath}/roz/step2
	mkdir -p ${m1_OutputPath}/roz/SNPolisher
	mv ${m1_OutputPath}/Final_Output_${gen_AnalysisName}_sex_check* ${m1_OutputPath}/roz/.
	mv ${m1_OutputPath}/qc*txt ${m1_OutputPath}/roz/.
	mv ${m1_OutputPath}/AxiomGT1.calls_rsids_psids_step18_no_duplicates_forvcf_AllelesOrderFixed.chr*.vcf.gz ${m1_OutputPath}/roz/.
	mv ${m1_OutputPath}/step1/AxiomGT1.report.txt ${m1_OutputPath}/roz/.
	mv ${m1_OutputPath}/step2/AxiomGT1.report.txt ${m1_OutputPath}/roz/.
	mv ${m1_OutputPath}/SNPolisher/Ps.performance.txt ${m1_OutputPath}/roz/.
	mv ${m1_OutputPath}/SNPolisher/metrics.txt ${m1_OutputPath}/roz/.

	rm -r ${m1_OutputPath}/step1 ${m1_OutputPath}/step2 ${m1_OutputPath}/SNPolisher 
	rm ${m1_OutputPath}/*
	mv ${m1_OutputPath}/roz/* {m1_OutputPath}/.
    fi

