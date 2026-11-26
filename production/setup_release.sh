#!/bin/bash
# Creates CMSSW_10_6_30_patch1 (UL 2017 low-PU MC chain release, RunIILowPUSummer20UL17) next to this script, installs the
# packages of cmssw_packages/Instanton into it and builds them.
# Run inside the EL7 container:  /cvmfs/cms.cern.ch/common/cmssw-el7 -- bash setup_release.sh
set -e
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=slc7_amd64_gcc700
cd "$(dirname "$0")"
HERE=$(pwd)
[ -d CMSSW_10_6_30_patch1 ] || scram p CMSSW CMSSW_10_6_30_patch1
mkdir -p CMSSW_10_6_30_patch1/src/Instanton
cp -r "$HERE"/cmssw_packages/Instanton/* CMSSW_10_6_30_patch1/src/Instanton/
cd CMSSW_10_6_30_patch1/src && eval "$(scram runtime -sh)" && scram b -j4
echo "release ready: $CMSSW_BASE"
