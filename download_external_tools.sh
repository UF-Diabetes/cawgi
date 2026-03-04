##########################################################################
#### WORKFLOW VARIABLES
##########################################################################

# Master paths
#gen_InstallationPath=/path/to/workflow

    gen_InstallationPath=/orange/brusko/jrbnewman/UFDIchip_git
    gen_EnvironmentPath=/blue/brusko/jrbnewman/conda/envs/UFDIchip
    gen_ScriptsPath=${gen_InstallationPath}/R
    gen_ResourcesPath=${gen_InstallationPath}/resources

# create binaries folder
    mkdir -p ${gen_InstallationPath}/bin

# create external tools folder for downloading software
    #mkdir -p ${gen_InstallationPath}/external_tools
    mkdir -p $(pwd)/external_tools


##########################################################################
#### PRE-WORKFLOW: Download external software packages
#######################################################$$$################

    bin_R42=${gen_EnvironmentPath}/bin/R
    bin_Rscript=${gen_EnvironmentPath}/bin/R

## Install starmie R package
## This needs to be done via R
    echo "Installing R package starmie..."
    ${bin_Rscript} -e "devtools::install_github(\"sa-lee/starmie\")"

    #cd ${gen_InstallationPath}/external_tools
    cd $(pwd)/external_tools

## APT binaries from Thermo Fisher
    echo "Installing Analysis Power Tools..."
    mkdir -p ${gen_InstallationPath}/bin/APT
    curl -L -o apt_2.12.0_linux_64_x86_binaries.zip https://downloads.thermofisher.com/APT/APT_2.12.0/apt_2.12.0_linux_64_x86_binaries.zip
    unzip apt_2.12.0_linux_64_x86_binaries.zip -d ${gen_InstallationPath}/bin/APT

## SNPolisher R package from Thermo Fisher
    # curl -L -o SNPolisher_3.0.zip https://downloads.thermofisher.com/SNPolisher_3.0.zip
    # unzip SNPolisher_3.0.zip

## SNP2HLA package
    echo "Installing SNP2HLA and dependencies..."
    curl -o SNP2HLA_1.0.3.tar.gz https://software.broadinstitute.org/mpg/snp2hla/data/SNP2HLA_package_v1.0.3.tar.gz
    tar -xzf SNP2HLA_1.0.3.tar.gz
    mv $(pwd)/SNP2HLA_package_v1.0.3 ${gen_InstallationPath}/bin/SNP2HLA

## Beagle v3.0.4
    curl -L -o beagle_3.0.4.zip https://faculty.washington.edu/browning/beagle/recent.versions/beagle_3.0.4_05May09.zip
    unzip beagle_3.0.4.zip
    mv $(pwd)/beagle.3.0.4/beagle.jar ${gen_InstallationPath}/bin/SNP2HLA/SNP2HLA/beagle.jar
    mv $(pwd)/beagle.3.0.4/utility/*.jar ${gen_InstallationPath}/bin/SNP2HLA/SNP2HLA/
    rm -r $(pwd)/beagle.3.0.4

## PLINK v1.0.7 (SNP2HLA needs this, but 1.9 should be okay?)
    curl -L -o plink107.zip https://s3.amazonaws.com/plink1-assets/1.07/plink1_linux_x86_64.zip
    unzip plink107.zip
    mv $(pwd)/plink-1.07-x86_64/plink ${gen_InstallationPath}/bin/SNP2HLA/SNP2HLA/plink
    rm -r $(pwd)/plink-1.07-x86_64

## King v2.3.0
    echo "Installing KING..."
    mkdir -p ${gen_InstallationPath}/bin/KING
    curl -L -o king230.tar.gz https://www.kingrelatedness.com/executables/Linux-king230.tar.gz
    tar -xzf king230.tar.gz -C ${gen_InstallationPath}/bin/KING #xzf = eXtract Ze (the) File!

## HLA PRS toolkit
    echo "Installing HLA PRS Toolkit..."
    curl -L -o hla-prs-toolkit-0.1beta.zip https://github.com/USF-HII/hla-prs-toolkit/archive/refs/tags/0.1-beta.zip
    unzip hla-prs-toolkit-0.1beta.zip
    mv $(pwd)/hla-prs-toolkit-0.1-beta ${gen_InstallationPath}/bin/hla-prs-toolkit

## Top-LD package
    echo "Installing Top-LD API..."
    curl -L -o topld_apt.zip https://github.com/linnabrown/topld_api/archive/refs/heads/main.zip
    unzip topld_apt.zip
    mv $(pwd)/topld_api-main ${gen_InstallationPath}/bin/topLD

