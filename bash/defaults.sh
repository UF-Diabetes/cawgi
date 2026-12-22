#!/bin/bash

# Default paramter settings

## General parameters
    gen_InstallationPath=${srcDir}
    gen_EnvironmentPath=/usr/local/bin
    gen_ResourcesPath=${srcDir}/resources
    gen_ScriptsPath=${srcDir}/R
    gen_AnalysisName="My_Genotyping_Analysis"
    gen_TopmedImputedDataPath=""
    gen_MichiganHLAImputedDataPath=""
    gen_SuppressLogo="false"

## Modules to run	

    gen_runModule1="true"
    gen_runModule2="true"
    gen_runModule3="true"
    gen_runModule4="false"
    gen_runCleanUp="true"
    gen_UseInternalNames="false"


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
    bin_PRSedm=${gen_InstallationPath}/bin/prsedm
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
    res_T1GRS_resources=${gen_ResourcesPath}/T1GRS_resources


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
    m4_OutputPath=""

    # GoldenRetriever options
    m4_runGRSretriever="true"
    m4_CustomAdditiveModel=""
    m4_CustomHLADQModel=""
    m4_CustomHLAInteractionModel=""
    m4_CustomHLARank=""
    m4_PGSCatalogID=""
    m4_InputPRSedmDB=""
    m4_InputPRSedmJSON=""
    m4_InputPRSedmName=""
    m4_OutputCustomName=""
    m4_OutputGRPath=""
    m4_OutputCustomDB=""
    m4_OutputCustomJSON=""
    m4_FindProxyVariants="true"
    m4_ProxyReferencePopulation="EUR"
    m4_ProxyR2Min=0.9
    m4_ProxyDPrimeMin=0.9
    m4_ProxyMAFMin=0.05
    m4_LDLinkToken=""
    m4_ProxyDistanceMax=100000
    m4_ProxyImputationMetric="R2"
    m4_ProxyImputationQualityMin=0.9

    # PRSedm options
    m4_runPRSedm="true"
    m4_PRSedmCustomDB=""
    m4_PRSedmCustomJSON=""
    m4_PRSedmDownloadModels="false"
    m4_PRSSedmEstimateRef=""
    m4_PRSedmGenotypeColumn="GT"
    m4_PRSedmHgBuild="hg38"
    m4_PRSedmScores=""
    m4_PRSedmNtasks=1
    m4_PRSedmBatchSize=5000

    # T1GRS options
    m4_runT1GRS="true"
    m4_runT1GRSPrep="true"
    m4_T1GRSInputVCF="${m4_OutputPath}/T1GRS_variants.vcf"
    m4_T1GRSr3Variants="${res_T1GRS_resources}/T1GRS_allele_order.txt"
    m4_T1GRSr2Snps="${res_T1GRS_resources}/ALL5_199_TOPMED_SUSIE_HLA_T1D_signals_updateID_r3.vcf.alleles"
    m4_T1GRSAlleleOrder="${res_T1GRS_resources}/ALL5_199_TOPMED_SUSIE_HLA_T1D_signals_updateID.vcf.allele"
    m4_T1GRSCatboostAll="${res_T1GRS_resources}/ALL_No_PCS_catboost.ubj"
    m4_T1GRSCatboostNonHLA="${res_T1GRS_resources}/NonHLA_No_PCS_catboost.ubj"
    m4_T1GRSCatboostHLA="${res_T1GRS_resources}/HLA_No_PCS_catboost.ubj"
    m4_T1GRSCatboostAllColumns="${res_T1GRS_resources}/ALL_columns.txt"
    m4_T1GRSCatboostHLAColumns="${res_T1GRS_resources}/HLA_columns.txt"
    m4_T1GRSCatboostNonHLAColumns="${res_T1GRS_resources}/nonHLA_columns.txt"
    m4_T1GRSTotalPercentiles="${res_T1GRS_resources}/T1GRS_total_percentile_risk.txt"
    m4_T1GRSHLAPercentiles="${res_T1GRS_resources}/T1GRS_MHC_percentile_risk.txt"
    m4_T1GRSnonHLAPercentiles="${res_T1GRS_resources}/T1GRS_nonMHC_percentile_risk.txt"
    m4_T1GRSSampleMetadata=""
    m4_T1GRSVariantToCellIndex="${res_T1GRS_resources}/T1GRS_variant_to_cell_annotation.txt"
    m4_T1GRSVariantToGene="${res_T1GRS_resources}/T1GRS_variant_to_gene_annotation.txt"
    m4_T1GRSZtestPermutations=100
    m4_T1GRSZtestAlpha=0.05
    m4_T1GRSnumPCs=175
    m4_T1GRSnumNeighbours=120
    m4_T1GRSUMAPdistance=0.15
    m4_T1GRSminK=2
    m4_T1GRSmaxK=8
    m4_T1GRSClusteringResMin=0.1
    m4_T1GRSClusteringResMax=1
    m4_T1GRSClusteringResStep=0.05
    m4_T1GRSPlotVariableList=""
