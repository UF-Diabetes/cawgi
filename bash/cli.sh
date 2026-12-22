#/bin/bash

# cli.sh - Command line interface parser

## Function to load config file
	load_config() {
		local cfg="$1"
		#[[ if "$cfg" ]] || { echo "Config file not found: $cfg"; exit 1; }
                if [[ ! -e "$cfg" ]]; then 
                       echo "Config file not found: $cfg"
                       exit 1
                fi
		set -a
		source "$cfg"
		set +a
	}

## Parse command line arguments

        if [[ "$#" -eq 0 ]]; then
              echo "Error: no arguments specified."
              usage
              exit 1 
        fi



	while [[ $# -gt 0 ]]; do
	    case "$1" in
	                -h|--help) usage; exit 0;;
			--show-logo) show_logo; exit 0 ;;
			--suppress-logo) gen_SuppressLogo="true"; shift ;;
			--citation) citation; exit 0 ;;
			--version) show_version; exit 0;;

			# Config and module invocation
		        --config) gen_configFile="$2"; shift 2 ;;
			--run-module1) gen_runModule1="true"; shift ;;
			--run-module2) gen_runModule2="true"; shift ;;
			--run-module3) gen_runModule3="true"; shift ;;
			--run-module4) gen_runModule4="true"; shift ;;
			--clean-up) gen_runCleanUp="true"; shift ;;
			--internal-names) gen_UseInternalNames="true"; shift ;;
			
			# Environmental variables
			--analysis-name) gen_AnalysisName="$2"; shift 2 ;;
			--environment-path) gen_EnvironmentPath="$2"; shift 2 ;;
			--install-path) gen_InstallationPath="$2"; shift 2 ;;
			--resources-path) gen_ResourcesPath="$2"; shift 2 ;;
			--scripts-path) gen_ScriptsPath="$2"; shift 2 ;;
			--bcftools-binary) bin_BCFtools="$2"; shift 2 ;;
			--plink19-binary) bin_Plink19="$2"; shift 2 ;;
			--plink20-binary) bin_Plink20="$2"; shift 2 ;;
			--r42-binary-path) bin_R42="$2"; shift 2 ;;
			--rscript-binary) bin_Rscript="$2"; shift 2 ;;
			--apt-binary-path) bin_APT="$2"; shift 2 ;;
			--snp2hla-binary-path) bin_Snp2Hla="$2"; shift 2 ;;
			--python38-binary) bin_Python38="$2"; shift 2 ;;
			--hlatoolkit-binary-path) bin_HLAToolkit="$2"; shift 2 ;;
			--admixture-binary) bin_Admixture="$2"; shift 2 ;;
			--king-binary) bin_King="$2"; shift 2 ;;
			--topld-binary) bin_TopLd="$2"; shift 2 ;;
			
			# Module 1 variables
			--qc-outpath) m1_OutputPath="$2"; shift 2 ;;
			--cel-design-file) m1_CelDesignFile="$2"; shift 2 ;;
			--sample-metadata) m1_SampleMetadata="$2"; shift 2 ;;
			--reported-sex) m1_ReportedSexXls="$2"; shift 2 ;;
			--apt-annotations-path) res_APTAnnotations="$2"; shift 2 ;;
			--qc-args-xml) m1_qcArgXml="$2"; shift 2 ;;
			--qc-step1-xml) m1_qcStep1Xml="$2"; shift 2 ;;
			--qc-step2-xml) m1_qcStep2Xml="$2"; shift 2 ;;
			--apt-annotation-db) m1_chipAnnotationDb="$2"; shift 2 ;;
			--apt-annotation-table) m1_chipAnnotationTable="$2"; shift 2 ;;
			--ps2snp) m1_ps2SnpFile="$2"; shift 2 ;;
			--fasta) res_Fasta="$2"; shift 2 ;;
			--1000genomes-reference-path) res_1000GenomesSNPReferencePath="$2"; shift 2 ;;
			--1000genomes-reference-basename) res_1000GenomesSNPReference="$2"; shift 2 ;;
			
			# Module 2 variables
			--hla-outpath) m2_HlaOutputPath="$2"; shift 2 ;;
			--hla-3main-outpath) m2_Hla3MainOutputPath="$2"; shift 2 ;;
			--hla-codes) m2_HlaCodes="$2"; shift 2 ;;
			--snp2hla-reference) res_Snp2HlaReference="$2"; shift 2 ;;
			
			# Module 3 variables
			--admixture-outpath) m3_AdxmixtureOutputPath="$2"; shift 2 ;;
			--kinship-outpath) m3_KinshipOutputPath="$2"; shift 2 ;;
			--admixture-reference-path) res_1000GenomesAdmixtureReferencePath="$2"; shift 2 ;;
			--admixture-reference-basename) res_1000GenomesAdmixtureReference="$2"; shift 2 ;;
			--admixture-reference-metadata) res_1000GenomesMetadata="$2"; shift 2 ;;
			--admixture-reference-relatedness) res_1000GenomesRelatedness="$2"; shift 2 ;;
			--report-templates-path) res_ReportTemplates="$2"; shift 2 ;;
			
			# Module 4 variables
			--topmed-imputed-data-path) gen_TopmedImputedDataPath="$2"; shift 2 ;;
			--michigan-hla-imputed-data-path) gen_MichiganHLAImputedDataPath="$2"; shift 2 ;;
			--prs-output-path) m4_OutputPath="$2"; shift 2 ;;
			--run-golden-retriever) m4_runGRSretriever="true"; shift ;;
			--custom-additive-model-file) m4_CustomAdditiveModel="$2"; shift 2 ;;
			--custom-hla-dq-variant-file) m4_CustomHLADQModel="$2"; shift 2 ;;
			--custom-hla-interaction-model-file) m4_CustomHLAInteractionModel="$2"; shift 2 ;;
			--custom-hla-ranking-file) m4_CustomHLARank="$2"; shift 2 ;;
			--pgs-id) m4_PGSCatalogID="$2"; shift 2 ;;
			--input-prsedm-db) m4_InputPRSedmDB="$2"; shift 2 ;;
			--input-prsedm-json) m4_InputPRSedmJSON="$2"; shift 2 ;;
			--prsedm-model-name) m4_InputPRSedmName="$2"; shift 2 ;;
			--custom-model-name) m4_OutputCustomName="$2"; shift 2 ;;
			--custom-model-output-path) m4_OutputGRPath="$2"; shift 2 ;;
			--custom-model-prsedm-db-out) m4_OutputCustomDB="$2"; shift 2 ;;
		        --custom-model-prsedm-json-out) m4_OutputCustomJSON="$2"; shift 2 ;;
			--find-proxies) m4_FindProxyVariants="true"; shift ;;
			--proxy-reference-population) m4_ProxyReferencePopulation="$2"; shift 2 ;;
			--proxy-min-r2) m4_ProxyR2Min="$2"; shift 2 ;;
			--proxy-min-dprime) m4_ProxyDPrimeMin="$2"; shift 2 ;;
			--proxy-min-maf) m4_ProxyMAFMin="$2"; shift 2 ;;
			--proxy-ldlink-token) m4_LDLinkToken="$2"; shift 2 ;;
			--proxy-max-distance) m4_ProxyDistanceMax="$2"; shift 2 ;;
			--proxy-imputation-metric) m4_ProxyImputationMetric="$2"; shift 2 ;;
			--proxy-min-imputation-quality) m4_ProxyImputationQualityMin="$2"; shift 2 ;;
			--run-prsedm) m4_runPRSedm="true"; shift ;;
			--prsedm-custom-db) m4_PRSedmCustomDB="$2"; shift 2 ;;
			--prsedm-custom-json) m4_PRSedmCustomJSON="$2"; shift 2 ;;
			--prsedm-download-models) m4_PRSedmDownloadModels="true"; shift ;;
			--prsedm-estimation-reference) m4_PRSSedmEstimateRef="$2"; shift 2 ;;
			--prsedm-genotype-col) m4_PRSedmGenotypeColumn="$2"; shift 2 ;;
			--prsedm-genome-build) m4_PRSedmHgBuild="$2"; shift 2 ;;
			--prsedm-models-to-calculate) m4_PRSedmScores="$2"; shift 2 ;;
			--prsedm-n-tasks) m4_PRSedmNtasks="$2"; shift 2 ;;
			--prsedm-batch-size) m4_PRSedmBatchSize="$2"; shift 2 ;;
			--run-t1grs) m4_runT1GRS="true"; shift ;;
			--run-t1grs-prep) m4_runT1GRSPrep="true"; shift ;;
			--t1grs-snp-file) m4_T1GRSSNPfile="$2"; shift 2 ;;
			--t1grs-r3-variants) m4_T1GRSr3Variants="$2"; shift 2 ;;
			--t1grs-r2-snps) m4_T1GRSr2Snps="$2"; shift 2 ;;
			--t1grs-allele-order) m4_T1GRSAlleleOrder="$2"; shift 2 ;;
			--t1grs-catboost-model-all) m4_T1GRSCatboostAll="$2"; shift 2 ;;
			--t1grs-catboost-model-nonhla) m4_T1GRSCatboostNonHLA="$2"; shift 2 ;;
			--t1grs-catboost-model-hla) m4_T1GRSCatboostHLA="$2"; shift 2 ;;
			--t1grs-columns-all) m4_T1GRSCatboostAllColumns="$2"; shift 2 ;;
			--t1grs-columns-hla) m4_T1GRSCatboostHLAColumns="$2"; shift 2 ;;
			--t1grs-columns-nonhla) m4_T1GRSCatboostNonHLAColumns="$2"; shift 2 ;;
			--t1grs-percentiles-all) m4_T1GRSTotalPercentiles="$2"; shift 2;;
			--t1grs-percentiles-hla) m4_T1GRSHLAPercentiles="$2"; shift 2 ;;
			--t1grs-percentiles-nonhla) m4_T1GRSnonHLAPercentiles="$2"; shift 2 ;;
			--t1grs-sample-metadata) m4_T1GRSSampleMetadata="$2"; shift 2 ;;
			--t1grs-pcs) m4_T1GRSnumPCs="$2"; shift 2 ;;
			--t1grs-n-neighbors) m4_T1GRSnumNeighbours="$2"; shift 2 ;;
			--t1grs-umap-distance) m4_T1GRSUMAPdistance="$2"; shift 2 ;;
			--t1grs-plot-variable-list) m4_T1GRSPlotVariableList="$2"; shift 2 ;;
 
			*) echo "Unknown option: $1"; usage; exit 1 ;;
		esac
	done

					  
## Load config file
	if [[ -n "${gen_configFile}" ]]; then load_config "${gen_configFile}"; fi

## If logo suppression is not enabled then print a corgi face to the terminal
	if [[ "${gen_SuppressLogo}" != "true" ]]; then show_logo; fi
	
## Validate required variables
	### Required general variables
	required_vars_gen=(
	gen_EnvironmentPath
	gen_InstallationPath
	gen_AnalysisName
	)
	
	for v in "${required_vars_gen[@]}"; do
        echo "${!v}"
   	if [[ -z "${!v}" ]]; then echo "Missing required variable: $v"; exit 1; fi
	done
	
	### Required Module 1 variables
	required_vars_m1=(
	res_APTAnnotations
	m1_CelDesignFile
	m1_chipAnnotationDb
	m1_chipAnnotationTable
	m1_OutputPath
	m1_ps2SnpFile
	m1_qcArgXml
	m1_qcStep1Xml
	m1_qcStep2Xml
	m1_ReportedSexXls
	m1_SampleMetadata
	)
	
	if [[ "$gen_runModule1" == "true" ]]; then
		for v in "${required_vars_m1[@]}"; do
                if [[ -z "${!v}" ]]; then echo "Missing required variable: $v"; exit 1; fi
	done
	fi
	
	### Required Module 2 variables
	required_vars_m2=(
	m2_Hla3MainOutputPath
	m2_HlaOutputPath
	)
	
	if [[ "$gen_runModule2" == "true" ]]; then
		for v in "${required_vars_m2[@]}"; do
                if [[ -z "${!v}" ]]; then echo "Missing required variable: $v"; exit 1; fi
	done
	fi	
	
	### Required Module 3 variables
	required_vars_m3=(
	m3_AdxmixtureOutputPath
	m3_KinshipOutputPath
	)
	
	if [[ "$gen_runModule3" == "true" ]]; then
		for v in "${required_vars_m3[@]}"; do
                if [[ -z "${!v}" ]]; then echo "Missing required variable: $v"; exit 1; fi
	done    
	fi
	
	### Required Module 4 variables
	required_vars_gr_proxy=(
	    bin_TopLd
	    m4_ProxyReferencePopulation
	    m4_ProxyR2Min
	    m4_ProxyDPrimeMin
	    m4_ProxyMAFMin
	    m4_ProxyDistanceMax
	    m4_ProxyImputationMetric
	    m4_ProxyImputationQualityMin
	)

	required_vars_prsedm=(
	    m4_PRSedmGenotypeColumn
	    m4_PRSedmHgBuild
	    m4_PRSedmScores
	    m4_PRSedmNtasks
	    m4_PRSedmBatchSize
	)

	required_vars_t1grs_prep=(
	    gen_TopmedImputedDataPath
	    gen_MichiganHLAImputedDataPath
	    m4_T1GRSSNPfile
	)

	required_vars_t1grs_exec=(
	    m4_T1GRSSNPfile
	    m4_T1GRSInputVCF
	    m4_T1GRSr3Variants
	    m4_T1GRSSNPfile
	    m4_T1GRSr2Snps
	    m4_T1GRSAlleleOrder
	    m4_T1GRSCatboostAll
	    m4_T1GRSCatboostNonHLA
	    m4_T1GRSCatboostHLA
	    m4_T1GRSCatboostAllColumns
	    m4_T1GRSCatboostHLAColumns
	    m4_T1GRSCatboostNonHLAColumns
	    m4_T1GRSTotalPercentiles
	    m4_T1GRSHLAPercentiles
	    m4_T1GRSnonHLAPercentiles
	    m4_T1GRSSampleMetadata
	    m4_T1GRSVariantToCellIndex
	    m4_T1GRSVariantToGene
	    m4_T1GRSZtestPermutations
	    m4_T1GRSZtestAlpha
	    m4_T1GRSnumPCs
	    m4_T1GRSnumNeighbours
	    m4_T1GRSUMAPdistance
	    m4_T1GRSminK
	    m4_T1GRSmaxK
	    m4_T1GRSClusteringResMin
	    m4_T1GRSClusteringResMax
	    m4_T1GRSClusteringResStep
	    m4_T1GRSPlotVariableList
	)
	if [[ "{gen_runModule4}" == "true" ]]; then
	    # Check if output path is specified
	    if [[ -z "${m4_OutputPath}" ]]; then echo "Missing required variable: m4_OutputPath"; exit 1; fi
	    # Check if GoldenRetriever, PRSedm, or T1GRS have been invoked
	    if [[ (-z "${m4_runGRSretriever}" || "${m4_runGRSretriever}" != "true") &&
		      (-z "${m4_runPRSedm}" || "${m4_runPRSedm}") &&
		      (-z "${m4_runT1GRS}" || "${m4_runT1GRS}") ]]; then
		echo "At least one of variables m4_runGRSretriever, m4_runPRSedm, and/or m4_runT1GRS are missing. Set at least one to true to run Module 4.";
		exit 1;
	    fi
	    if [[ "${m4_runGRSretriever}" == "true" ]]; then
		if [[ ( -z "${m4_CustomAdditiveModel}" || (-z "${m4_CustomHLADQModel}" && -z "${m4_CustomHLAInteractionModel}")) ||
			  -z "${m4_PGSCatalogID}" || -z "${m4_InputPRSedmName}" ]]; then
		    echo "No inputs for GoldenRetriever supplied. Please provide one of the following:"
		    echo "1. m4_CustomAdditiveModel and/or m4_CustomHLADQModel AND m4_CustomHLAInteractionModel; "
		    echo "2. PGS Catalog accession ID; or "
		    echo "3. Existing PRSedm model name (include m4_InputPRSedmDB and m4_InputPRSedmJSON if using a custom PRSedm database)."
		fi
		if [[ "${m4_FindProxyVariants}" == "true" ]]; then
		    for v in "${required_vars_gr_proxy[@]}"; do
			if [[ -z "${!v}" ]]; then echo "Missing required variable: $v"; exit 1; fi
		    done
		fi
	    fi
	    if [[ "${m4_runPRSedm}" == "true" ]]; then
		for v in "${required_vars_prsedm[@]}"; do
		    if [[ -z "${!v}" ]]; then echo "Missing required variable: $v"; exit 1; fi
		done
	    fi
	    
	    if [[ "${m4_runT1GRS}" == "true" ]]; then
		if [[ "${m4_runT1GRSPrep}" == "true" ]]; then
		    for v in "${required_vars_t1grs_prep[@]}"; do
			if [[ -z "${!v}" ]]; then echo "Missing required variable: $v"; exit 1; fi
		    done
		fi
		for v in "${required_vars_t1grs_exec[@]}"; do
		    if [[ -z "${!v}" ]]; then echo "Missing required variable: $v"; exit 1; fi
		done
	    fi
	fi
	
	
	
	
		
		       
		    
