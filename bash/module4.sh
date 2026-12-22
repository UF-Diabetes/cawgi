#!/bin/bash
##########################################################################
#### MODULE 4: polygenic risk score calculations
##########################################################################

mkdir -p ${m4_OutputPath}

# Prepare chromosome-to-VCF index file
    cd ${gen_TopmedImputedDataPath}
    for chr in {1..22}; do
        roz_vcf_file=$(find "${gen_TopmedImputedDataPath}" -type f -name "chr${chr}.dose.vcf.gz" |
		       awk '{ print length, $0 }' |
		       sort -n |
		       cut -d" " -f2- |
		       head -n 1)
	# index the VCF file if not already done
	if [[ ! -e ${roz_vcf_file}.tbi ]]; then tabix -f -p vcf ${roz_vcf_file}; fi
	if [[ "${chr}" == 1 ]]; then
	    printf "chr${chr}\t${roz_vcf_file}\n" > ${m4_OutputPath}/chr_to_vcf.txt
	else
	    printf "chr${chr}\t${roz_vcf_file}\n" >> ${m4_OutputPath}/chr_to_vcf.txt
	fi
    done

# Run GoldenRetriever

    if [[ "${m4_runGRSretriever}" == "true" ]]; then
	# GoldenRetriever is invoked
	GR_ARGS=()
        [[ -n "${m4_CustomAdditiveModel}" ]] && GR_ARGS+=("--prs-model" "${m4_CustomAdditiveModel}")
        [[ -n "${m4_CustomHLADQModel}" ]] && GR_ARGS+=("--hla-dq" "${m4_CustomHLADQModel}")
        [[ -n "${m4_CustomHLAInteractionModel}" ]] && GR_ARGS+=("--hla-interaction" "${m4_CustomHLAInteractionModel}")
        [[ -n "${m4_CustomHLARank}" ]] && GR_ARGS+=("--hla-rank" "${m4_CustomHLARank}")
        [[ -n "${m4_PGSCatalogID}" ]] && GR_ARGS+=("--pgs-id" "${m4_PGSCatalogID}")
        [[ -n "${m4_InputPRSedmDB}" ]] && GR_ARGS+=("--input-db" "${m4_InputPRSedmDB}")
        [[ -n "${m4_InputPRSedmJSON}" ]] && GR_ARGS+=("--input-json" "${m4_InputPRSedmJSON}")
        [[ -n "${m4_InputPRSedmName}" ]] && GR_ARGS+=("--input-model-name" "${m4_InputPRSedmName}")
        [[ -n "${m4_OutputCustomName}" ]] && GR_ARGS+=("--output-model-name" "${m4_OutputCustomName}")
        [[ -n "${m4_OutputGRPath}" ]] && GR_ARGS+=("--output-path" "${m4_OutputGRPath}")
        [[ -n "${m4_OutputCustomDB}" ]] && GR_ARGS+=("--output-db" "${m4_OutputCustomDB}")
        [[ -n "${m4_OutputCustomJSON}" ]] && GR_ARGS+=("--output-json" "${m4_OutputCustomJSON}")
        [[ -n "${m4_FindProxyVariants}" ]] && GR_ARGS+=("--find-proxies" "${m4_FindProxyVariants}")
        [[ -e "${m4_OutputPath}/chr_to_vcf.txt" ]] && GR_ARGS+=("--vcf-list" "${m4_OutputPath}/chr_to_vcf.txt")
        [[ -n "${bin_TopLd}" ]] && GR_ARGS+=("--topld-path" "${bin_TopLd}")
        [[ -n "${m4_ProxyReferencePopulation}" ]] && GR_ARGS+=("--proxy-pop" "${m4_ProxyReferencePopulation}")
        [[ -n "${m4_ProxyR2Min}" ]] && GR_ARGS+=("--proxy-r2" "${m4_ProxyR2Min}")
        [[ -n "${m4_ProxyDPrimeMin}" ]] && GR_ARGS+=("--proxy-dprime" "${m4_ProxyDPrimeMin}")
        [[ -n "${m4_ProxyMAFMin}" ]] && GR_ARGS+=("--proxy-maf" "${m4_ProxyMAFMin}")
        [[ -n "${m4_LDLinkToken}" ]] && GR_ARGS+=("--ldlink-token" "${m4_LDLinkToken}")
        [[ -n "${m4_ProxyDistanceMax}" ]] && GR_ARGS+=("--proxy-distance" "${m4_ProxyDistanceMax}")
        [[ -n "${m4_ProxyImputationMetric}" ]] && GR_ARGS+=("--imputation-metric" "${m4_ProxyImputationMetric}")
        [[ -n "${m4_ProxyImputationQualityMin}" ]] && GR_ARGS+=("--imputation-threshold" "${m4_ProxyImputationQualityMin}")

	${bin_Rscript} ${gen_ScriptsPath}/GoldenRetriever.R "${GR_ARGS[@]}"
    fi

# Invoke PRSedm
    if [[ "${m4_runPRSedm}" == "true" ]]
    then
        if [[ "${m4_PRSedmCustomDB}" != "" && "${m4_PRSedmCustomJSON}" != "" ]]
	then
   	   # If both a custom db and json file are provided only then run below
           export PRSEDM_SQL_PATH="${m4_PRSedmCustomDB}"
           export PRSEDM_META_PATH="${m4_PRSedmCustomJSON}"
        elif [[ "${m4_PRSedmDownloadModels}" == "true" ]]
	then
	    # else download the built-in models. Won't re-download if they already exist
	    prsedm --getsql
            
	fi

        # run PRSedm
	if [[ -n "${m4_PRSSedmEstimateRef}" ]]
	then  ${bin_PRSedm} --vcf ${m4_OutputPath}/chr_to_vcf.txt \
	                  --col ${m4_PRSedmGenotypeColumn} \
		          --build ${m4_PRSedmHgBuild} \
		          --scores ${m4_PRSedmScores} \
 		          --estimate ${m4_PRSSedmEstimateRef} \   ### make this an optional extra
	                  --ntasks ${m4_PRSedmNtasks} \
		          --batch-size ${m4_PRSedmBatchSize} \
		          --output ${m4_OutputPath}/PRSedm_output.txt \
		          --full
	else
	    ${bin_PRSedm} --vcf ${m4_OutputPath}/chr_to_vcf.txt \
	                  --col ${m4_PRSedmGenotypeColumn} \
		          --build ${m4_PRSedmHgBuild} \
		          --scores ${m4_PRSedmScores} \
	                  --ntasks ${m4_PRSedmNtasks} \
		          --batch-size ${m4_PRSedmBatchSize} \
		          --output ${m4_OutputPath}/PRSedm_output.txt \
		          --full
        fi
    fi
    

# T1GRS implementation
    if [[ "${m4_runT1GRS}" == "true" ]]; then
	# Extract T1GRS variants from TOPMed and Michigan HLA imputated genotypes

	mkdir -p ${m4_OutputPath}
        cd ${m4_OutputPath}

	if [[ "${m4_runT1GRSPrep}" == "true" ]]; then
 	    for chr in {1..22}; do
	        echo "Extracting TOPMed variants from chromsome ${chr}"
		vcf=$(cut -f2 ${m4_OutputPath}/chr_to_vcf.txt | grep "chr${chr}.dose")
		dt=$(date '+%d/%m/%Y %H:%M:%S')
		echo "$dt"
		${bin_Plink20} --keep-allele-order \
			      --const-fid 0 \
			      --rm-dup retain-mismatch \
			      --recode vcf bgz \
			      --extract ${m4_T1GRSr2Snps} \
			      --out ${m4_OutputPath}/chr${chr}_Topmed_r3 --vcf ${vcf}
	    done
	    ${bin_Plink20} --extract ${m4_T1GRSr2Snps} \
			  --vcf ${gen_MichiganHLAImputedDataPath}/chr6.dose.vcf.gz \
			  --const-fid 0 \
			  --recode vcf bgz \
			  --out ${m4_OutputPath}/Michigan_HLA
	    
	    header_file="${m4_OutputPath}/chr1_Topmed_r3.vcf.gz"
	    zcat "$header_file" | awk '/^#CHROM/ && !header_printed { print; header_printed=1 }' > ${m4_T1GRSInputVCF}
	    for chr in {1..22}; do
		zcat ${m4_OutputPath}/chr${chr}_Topmed_r3.vcf.gz | awk '!/^#/ { print }' >>  ${m4_T1GRSInputVCF}
	    done
	    zcat ${m4_OutputPath}/Michigan_HLA.vcf.gz | awk '!/^#/ { print }' >>  ${m4_T1GRSInputVCF}
	fi

	
	${bin_Python} ${gen_ScriptsPath}/T1GRS_scoring_and_feature_analysis.py \
		      --t1grs-vcf ${m4_T1GRSInputVCF} \
	              --r3-variants-path ${m4_T1GRSr3Variants} \
		      --r2-snps-path ${m4_T1GRSr2Snps} \
		      --allele-order-path ${m4_T1GRSAlleleOrder} \
		      --catboost-all-model-path ${m4_T1GRSCatboostAll} \
		      --catboost-nohla-model-path ${m4_T1GRSCatboostNonHLA} \
		      --catboost-hlaonly-model-path ${m4_T1GRSCatboostHLA} \
		      --all-columns-path ${m4_T1GRSCatboostAllColumns} \
		      --hla-columns-path ${m4_T1GRSCatboostHLAColumns} \
		      --nonhla-columns-path ${m4_T1GRSCatboostNonHLAColumns} \
		      --total-percentiles-path ${m4_T1GRSTotalPercentiles} \
		      --mhc-percentiles-path ${m4_T1GRSHLAPercentiles} \
		      --nonmhc-percentiles-path ${m4_T1GRSnonHLAPercentiles} \
		      --output-prefix ${m4_OutputPath}/T1GRS_
	
    fi
 
