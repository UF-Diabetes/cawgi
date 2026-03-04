#!/usr/bin/env bash
set -euo pipefail

##########################################################################
# UFDI genotyping workflow
# Authors: Jeremy R B Newman (jrbnewman@ufl.edu) 
# Diabetes Institute, University of Florida
#
# Last modified: 2026-03-02
#
# Example usage: run_workflow --config $(pwd)/example_params_bash.txt
#
#                run_workflow --config $(pwd)/example_params_bash.txt \
#                             --run-module1 --run-module2 --run-module3
#
#
##########################################################################

##########################################################################
# Parse CLI/parameters
##########################################################################

    srcDir=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )

# Usage function
	source("${srcDir}/bash/usage.sh")

# Get default parameters
	source("${srcDir}/bash/defaults.sh")

# CLI/config file processing
	source("${srcDir}/bash/cli.sh")

# Add environment path to PATH variable
    export PATH:${gen_EnvironmentPath}:$PATH
	
##########################################################################
# Module 1 - Quality control and data processing
##########################################################################

# Run if flag to run Module 1 is set to true

	if [ "${gen_runModule1}" == "true" ]; then
	    source("${srcDir}/bash/module1.sh")
	fi

	
##########################################################################
# Module 2 - HLA imputation
##########################################################################

# Run if flag to run Module 2 is set to true

	if [ "${gen_runModule2}" == "true" ]; then
	    source("${srcDir}/bash/module2.sh")
	fi

	
##########################################################################
# Module 3 - Ancestry inference and kinship estimations
##########################################################################

# Run if flag to run Module 3 is set to true

	if [ "${gen_runModule3}" == "true" ]; then
	    source("${srcDir}/bash/module3.sh")
	fi

	
##########################################################################
# Module 4 - Polygenic risk score calculation
##########################################################################

# Run if flag to run Module 4 is set to true

	if [ "${gen_runModule4}" == "true" ]; then
	    source("${srcDir}/bash/module4.sh")
	fi


