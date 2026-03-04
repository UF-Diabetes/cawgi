#/bin/bash

# cli.sh - Command line interface parser

## Function to load config file
	load_config() {
		local cfg="$1"
		[[ if "$cfg" ]] || { echo "Config file not found: $cfg"; exit 1; }
		set -a
		source "$cfg"
		set +a
	}

## Parse command line arguments

	while [[ $# -gt 0 ]]; do
		case "$1" in
			--config) gen_configFile="$2"; shift 2 ;;
			--run-module1) gen_runModule1="true"; shift ;;
			--run-module2) gen_runModule2="true"; shift ;;
			--run-module3) gen_runModule3="true"; shift ;;
			--run-module4) gen_runModule4="true"; shift ;;

			-h|--help) usage; exit 0 ;;
			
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

			--hla-outpath) m2_HlaOutputPath="$2"; shift 2 ;;
			--hla-3main-outpath) m2_Hla3MainOutputPath="$2"; shift 2 ;;
			--hla-codes) m2_HlaCodes="$2"; shift 2 ;;
			--snp2hla-reference) res_Snp2HlaReference="$2"; shift 2 ;;

			--admixture-outpath) m3_AdxmixtureOutputPath="$2"; shift 2 ;;
			--kinship-outpath) m3_KinshipOutputPath="$2"; shift 2 ;;
			--admixture-reference-path) res_1000GenomesAdmixtureReferencePath="$2"; shift 2 ;;
			--admixture-reference-basename) res_1000GenomesAdmixtureReference="$2"; shift 2 ;;
			--admixture-reference-metadata) res_1000GenomesMetadata="$2"; shift 2 ;;
			--admixture-reference-relatedness) res_1000GenomesRelatedness="$2"; shift 2 ;;
			--report-templates-path) res_ReportTemplates="$2"; shift 2 ;;

			--imputed-data) gen_TopmedImputedDataPath="$2"; shift 2 ;;
			--run-t1d-grs1 ) m4_runT1DGrs1="true"; shift ;;
			--t1d-grs1-model) m4_T1DGrs1Model="$2"; shift 2 ;;
			--t1d-grs1-ranges) m4_T1DGrs1Ranges="$2"; shift 2 ;;
			--t1d-grs1-allele-codes) m4_T1DGrs1AlleleCodes="$2"; shift 2 ;;
			--t1d-grs1-outpath) m4_T1DGrs1OutputPath="$2"; shift 2 ;;

			--run-t1d-grs2) m4_runT1DGrs2="true"; shift ;;
			--t1d-grs2-model) m4_T1DGrs2Model="$2"; shift 2 ;;
			--t1d-grs2-ranges) m4_T1DGrs2Ranges="$2"; shift 2 ;;
			--t1d-grs2-allele-codes) m4_T1DGrs2AlleleCodes="$2"; shift 2 ;;
			--t1d-grs2-outpath) m4_T1DGrs2OutputPath="$2"; shift 2 ;;

			--run-t1d-aa-grs) m4_runT1DAAGrs="true"; shift ;;
			--t1d-aagrs-model) m4_T1DAAGrsModel="$2"; shift 2 ;;
			--t1d-aagrs-ranges) m4_T1DAAGrsRanges="$2"; shift 2 ;;
			--t1d-aagrs-allele-codes) m4_T1DAAGrsAlleleCodes="$2"; shift 2 ;;
			--t1d-aagrs-snp-ids) m4_T1DAAGrsSnpIds="$2"; shift 2 ;;
			--t1d-aagrs-outpath) m4_T1DAAGrsOutputPath="$2"; shift 2 ;;

			--run-custom-prs) m4_runCustomPrs="true"; shift ;;
			--custom-prs-name) m4_customPrsName="$2"; shift 2 ;;
			--custom-prs-model) m4_customPrsModel="$2"; shift 2 ;;
			--reference-population) m4_customPrsProxyReferencePopulation="$2"; shift 2 ;;
			--max-proxy-distance) m4_customPrsMaxProxyDistance="$2"; shift 2 ;;
			--min-proxy-r2) m4_customPrsMinProxyR2="$2"; shift 2 ;;
			--min-proxy-dprime) m4_customPrsMinProxyDprime="$2"; shift 2 ;;
			--min-proxy-maf) m4_customPrsMinProxyMAF="$2"; shift 2 ;;
			--min-imputation-cs) m4_customPrsMinImputeAvgCS="$2"; shift 2 ;;
			--min-imputation-r2) m4_customPrsMinImputeAvgR2="$2"; shift 2 ;;
			--custom-prs-outpath) m4_customPrsOutputPath="$2"; shift 2 ;;

			*) echo "Unknown option: $1"; usage; exit 1 ;;
		esac
	done

## Load config file
    [[ -n "${gen_configFile}" ]] && load_config "${gen_configFile}"
	
## Validate required variables
	### Required general variables
	required_vars_gen=(
	gen_EnvironmentPath
	gen_InstallationPath
	gen_AnalysisName
	)
	
	for v in "${required_vars_gen[@]}"; do
		[[ -n "${!v}" ]] || {echo "Missing required variable: $v"; exit 1; }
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
	
	if [ "$gen_runModule1" == "true" ]; then
		for v in "${required_vars_m1[@]}"; do
			[[ -n "${!v}" ]] || {echo "Missing required Module 1 variable: $v"; exit 1; }
		done    
	fi
	
	### Required Module 2 variables
	required_vars_m2=(
	m2_Hla3MainOutputPath
	m2_HlaOutputPath
	)
	
	if [ "$gen_runModule2" == "true" ]; then
		for v in "${required_vars_m2[@]}"; do
			[[ -n "${!v}" ]] || {echo "Missing required Module 2 variable: $v"; exit 1; }
		done    
	fi
	
	
	### Required Module 3 variables
	required_vars_m3=(
	m3_AdxmixtureOutputPath
	m3_KinshipOutputPath
	)
	
	if [ "$gen_runModule3" == "true" ]; then
		for v in "${required_vars_m3[@]}"; do
			[[ -n "${!v}" ]] || {echo "Missing required Module 3 variable: $v"; exit 1; }
		done    
	fi
	
	### Required Module 4 - T1D-GRS1 variables
	required_vars_m4a=(
	gen_TopmedImputedDataPath
	m4_T1DGrs1OutputPath
	)

	### Required Module 4 - T1D-GRS2 variables
	required_vars_m4b=(
	gen_TopmedImputedDataPath
	m4_T1DGrs2OutputPath
	)

	### Required Module 4 - T1D-AA-GRS variables
	required_vars_m4c=(
	gen_TopmedImputedDataPath
	m4_T1DAAGrsOutputPath
	)

	### Required Module 4 - Custom PRS variables
	required_vars_m4d=(
	gen_TopmedImputedDataPath
	m4_customPrsName
	m4_customPrsModel
	m4_customPrsOutputPath
	)
	
	if [ "$gen_runModule4" == "true" ]; then
	    if [ "$m4_runT1DGrs1" == "true" ]; then
			for v in "${required_vars_m4a[@]}"; do
				[[ -n "${!v}" ]] || {echo "Missing required Module 4 variable: $v"; exit 1; }
			done    
		fi
		if [ "$m4_runT1DGrs2" == "true" ]; then
			for v in "${required_vars_m4b[@]}"; do
				[[ -n "${!v}" ]] || {echo "Missing required Module 4 variable: $v"; exit 1; }
			done    
		fi
		if [ "$m4_runT1DAAGrs" == "true" ]; then
			for v in "${required_vars_m4c[@]}"; do
				[[ -n "${!v}" ]] || {echo "Missing required Module 4 variable: $v"; exit 1; }
			done    
		fi
		if [ "$m4_runCustomPrs" == "true" ]; then
			for v in "${required_vars_m4d[@]}"; do
				[[ -n "${!v}" ]] || {echo "Missing required Module 4 variable: $v"; exit 1; }
			done    
		fi
	fi
	

	
