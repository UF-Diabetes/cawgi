#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Import subworkflows

include { module1_qc } from './nextflow/module1_qc'
include { module2_hla } from './nextflow/module3_hla'
include { module3_ancestry } from './nextflow/module3_ancestry'
include { module4_prs } from './nextflow/module4_prs'

workflow {

    if (params.gen_runModule1 && params.gen_runModule2 && params.gen_runModule3) {
		// running the first three modules
	    mod1_out = module1_qc()
		module2_hla(mod1_out)
		module3_ancestry(mod1_out)
		
	} else if (params.gen_runModule1 && params.gen_runModule2) {
		// running modules 1 and 2
	    mod1_out = module1_qc()
		module2_hla(mod1_out)	

	} else if (params.gen_runModule1 && params.gen_runModule3) {
		// running modules 1 and 3
	    mod1_out = module1_qc()
		module3_ancestry(mod1_out)	
	
	} else if (params.gen_runModule2 && params.gen_runModule3) {
		// running modules 2 and 3, assuming genotyping data QC'd with another method
	    module2_hla()
		module3_ancestry()	

	} else if (params.gen_runModule1) {
		// running module 1 only
		module1_qc()

	} else if (params.gen_runModule2) {
		// running module 2 only
		module2_hla()

	} else if (params.gen_runModule3) {
		// running module 3 only
		module3_ancestry()

	}
	
	// Module 4 is standalone as it requires imputation
	if (params.gen_runModule4) {
		// run module 4
		module4_prs()
	}

}

