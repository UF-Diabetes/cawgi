#!/bin/bash

# Default paramter settings

## General parameters

	gen_InstallationPath=${srcDir}
	gen_EnvironmentPath=/usr/local/bin
	gen_ResourcesPath=${srcDir}/resources
	gen_ScriptsPath=${srcDir}/R
	gen_AnalysisName="My_Genotyping_Analysis"
	gen_TopmedImputedDataPath=""
	
## Modules to run	

	gen_runModule1="true"
    gen_runModule2="true"
    gen_runModule3="true"
    gen_runModule4="false"


## Binaries and paths to binaries

	### Binaries in environment
	bin_Plink19=${gen_EnvironmentPath}/bin/plink
	bin_Plink20=${gen_EnvironmentPath}/bin/plink2
	bin_Python38=${gen_EnvironmentPath}/bin/python3.8
	bin_R42=${gen_EnvironmentPath}/bin/R
	bin_Rscript=${gen_EnvironmentPath}/bin/Rscript
	bin_BCFtools=${gen_EnvironmentPath}/bin/bcftools

	### Other binaries/packages installed
	bin_APT=${gen_InstallationPath}/bin/APT
	bin_Snp2Hla=${gen_InstallationPath}/bin/SNP2HLA/SNP2HLA/SNP2HLA.csh
	bin_Admixture=${gen_EnvironmentPath}/bin/admixture
	bin_King=${gen_InstallationPath}/bin/KING/king
	bin_HLAToolkit=${gen_InstallationPath}/bin/hla-prs-toolkit
	bin_TopLd=${gen_InstallationPath}/bin/topLD/topld_api

## Resources
	res_1000GenomesSNPReferencePath=${gen_ResourcesPath}/1000genomes_phase3
	res_1000GenomesSNPReference=${res_1000GenomesSNPReferencePath}/all_phase3
	res_APTAnnotations=${gen_ResourcesPath}/APT_annotations
	
	res_Fasta=${gen_ResourcesPath}/GRCh38_full_analysis_set_plus_decoy_hla.fa

	res_Snp2HlaReference=${gen_ResourcesPath}/T1DGC_reference_panel_forSNP2HLA/T1DGC_REF

	res_1000GenomesAdmixtureReferencePath=${gen_ResourcesPath}/ADMIXTURE_reference_1000genomes_hg38
	res_1000GenomesAdmixtureReference=${res_1000GenomesAdmixtureReferencePath}/all_hg38
	res_1000GenomesMetadata=${res_1000GenomesAdmixtureReferencePath}/igsv_samples.tsv
	res_1000GenomesRelatedness=${res_1000GenomesAdmixtureReferencePath}/deg2_hg38.king.cutoff.out.id

	res_ReportTemplates=${gen_ResourcesPath}/report_templates



## Module 1
	m1_CelDesignFile=""
	m1_chipAnnotationDb=""
	m1_chipAnnotationTable=""
	m1_OutputPath=""
	m1_ps2SnpFile=""
	m1_qcArgXml=""
	m1_qcStep1Xml=""
	m1_qcStep2Xml=""
	m1_ReportedSexXls=""
	m1_SampleMetadata=""

## Module 2
	m2_Hla3MainOutputPath=""
	m2_HlaCodes="HLA_A,HLA_B,HLA_C,HLA_DPA1,HLA_DPB1,HLA_DQA1,HLA_DQB1,HLA_DRB1"
	m2_HlaOutputPath=""

## Module 3
	m3_AdxmixtureOutputPath=""
	m3_KinshipOutputPath=""

## Module 4
    m4_runT1DGrs1="true"
    m4_runT1DGrs2="true"
    m4_runT1DAAGrs="true"
    m4_runCustomPrs="false"
	
	m4_T1DGrs1Model=${gen_ResourcesPath}/T1D_PRS_models/Oram_et_al_2016_DiabetesCare_30-SNP_T1D_GRS1_model_TOPMed_R3.txt
	m4_T1DGrs1Ranges=${gen_ResourcesPath}/T1D_PRS_models/Oram_et_al_2016_DiabetesCare_30-SNP_T1D_GRS1_ranges_TOPMed_R3.txt
	m4_T1DGrs1AlleleCodes=${gen_ResourcesPath}/T1D_PRS_models/Oram_et_al_2016_DiabetesCare_30-SNP_T1D_GRS1_alleles_TOPMed_R3.txt
	m4_T1DGrs1OutputPath=""

	m4_T1DGrs2Model=${gen_ResourcesPath}/T1D_PRS_models/Sharp_et_al_2019_DiabetesCare_67-SNP_T1D_GRS2_model_TOPMed_R3.txt
	m4_T1DGrs2Ranges=${gen_ResourcesPath}/T1D_PRS_models/Sharp_et_al_2019_DiabetesCare_67-SNP_T1D_GRS2_ranges_TOPMed_R3.txt
	m4_T1DGrs2AlleleCodes=${gen_ResourcesPath}/T1D_PRS_models/Sharp_et_al_2019_DiabetesCare_67-SNP_T1D_GRS2_alleles_TOPMed_R3.txt
	m4_T1DGrs2OutputPath=""

	m4_T1DAAGrsModel=${gen_ResourcesPath}/T1D_PRS_models/OnengutGumuscu_2019_DiabetesCare_7-SNP_T1D_AAGRS_model.txt
	m4_T1DAAGrsRanges=${gen_ResourcesPath}/T1D_PRS_models/OnengutGumuscu_2019_DiabetesCare_7-SNP_T1D_AAGRS_ranges.txt
	m4_T1DAAGrsAlleleCodes=${gen_ResourcesPath}/T1D_PRS_models/OnengutGumuscu_2019_DiabetesCare_7-SNP_T1D_AAGRS_alleles.txt
	m4_T1DAAGrsSnpIds=${gen_ResourcesPath}/T1D_PRS_models/OnengutGumuscu_2019_DiabetesCare_7-SNP_T1D_AAGRS_SNP_ids.txt
	m4_T1DAAGrsOutputPath=""

	m4_customPrsName=""
	m4_customPrsModel=""
	m4_customPrsProxyReferencePopulation="EUR"
	m4_customPrsMinProxyR2=0.9
	m4_customPrsMinProxyDprime=0.9
	m4_customPrsMinProxyMAF=0.05
	m4_customPrsMaxProxyDistance=100000
	m4_customPrsMinImputeAvgCS=0.9
	m4_customPrsMinImputeAvgR2=0.9
	m4_customPrsOutputPath=""

