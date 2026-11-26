#!/bin/bash
# Regenerates data/pps_{singleRP,multiRP}.npy from the UL ZeroBias MiniAOD file of run 307076 used in the study (24k events).
# Run on lxplus with a valid grid proxy: bash run_pps_spectrum.sh
P=$(cd "$(dirname "$0")" && pwd); R=$(cd "$P/../../" && pwd)
F=root://cms-xrd-global.cern.ch//store/data/Run2017H/ZeroBias/MINIAOD/09Aug2019_UL2017_LowPU-v1/230000/C2471207-E6C1-8347-A791-51AAB4F7DA5D.root
env -i HOME=$HOME USER=$USER PATH=/usr/bin:/bin X509_USER_PROXY=${X509_USER_PROXY:-$HOME/x509up_u$(id -u)} \
  /cvmfs/cms.cern.ch/common/cmssw-el7 -- bash -c "source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=slc7_amd64_gcc700; \
  cd $R/CMSSW_10_6_30_patch1/src && eval \"\$(scram runtime -sh)\" && cd $P && \
  python pps_proton_spectrum_fwlite.py $F $R/analysis/colliding_bx_run307076.txt $P/data 2>&1 | grep -v -i warning"
