#!/bin/bash
# v2 (2026-11-23): keeps HF towers (towerMaker) and rechits (hfreco) in AODSIM/MiniAODSIM and writes HFTower/HFRecHit tables.
# CMSSW part of a feasibility job (run inside cmssw-el7): GEN,SIM (from HepMC) -> DIGI+PU -> RECO -> MiniAODv2 -> ntuple.
# Usage: cms_steps.sh <workdir> <tag>       (workdir contains events*.hepmc; outputs miniaodsim.root, ntuple.root)
set -e
W=$1; TAG=$2
P=/afs/cern.ch/work/j/jinw/public/Instanton_LRG/production
source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=slc7_amd64_gcc700
cd $P/CMSSW_10_6_30_patch1/src && eval "$(scram runtime -sh)" && cd $W
# MCFileSource reads only the FIRST file of fileNames: merge all events*.hepmc into one IO_GenEvent file, renumbering events
awk 'FNR == 1 && NR != 1 { skip = 1 } /^[[:space:]]*$/ || /^HepMC::IO_GenEvent-END_EVENT_LISTING/ { next }
     skip && /^HepMC::/ { next } /^E / { $2 = ++n } { print } END { print "HepMC::IO_GenEvent-END_EVENT_LISTING" }' \
  $(ls $W/events*.hepmc) > $W/merged_all.hepmc
echo "merged HepMC events: $(grep -c '^E ' $W/merged_all.hepmc)"
HEPMC=file:$W/merged_all.hepmc
KEEPHF='["keep *_towerMaker_*_*", "keep *_hfreco_*_*"]'   # full HF towers + rechits (not in standard AOD/MiniAOD) for a tower-level gap
step() {   # template, output-module, input, output
  cat > step_$1.py <<PYEOF
import sys; sys.path.insert(0, "$P/chain/templates")
from tmpl_$1_cfg import process
import FWCore.ParameterSet.Config as cms
process.source.fileNames = cms.untracked.vstring("$3".split(","))
process.maxEvents.input = -1
process.$2.fileName = "file:$4"
process.$2.outputCommands = list(process.$2.outputCommands) + $KEEPHF
from IOMC.RandomEngine.RandomServiceHelper import RandomNumberServiceHelper
RandomNumberServiceHelper(process.RandomNumberGeneratorService).populate()
PYEOF
  echo "=== $1 $(date)"; cmsRun step_$1.py > log_$1.txt 2>&1 || { tail -40 log_$1.txt; exit 1; }
}
step GENSIM RAWSIMoutput "$HEPMC" gensim.root
step DIGI RAWSIMoutput file:gensim.root digi.root
step RECO AODSIMoutput file:digi.root aodsim.root
step MINI MINIAODSIMoutput file:aodsim.root miniaodsim.root
cmsRun $P/CMSSW_10_6_30_patch1/src/Instanton/GenFilters/test/instantonNtuple_cfg.py inputFiles=file:miniaodsim.root \
  outputFile=ntuple.root isMC=True hfTowers=True > log_ntuple.txt 2>&1 || { tail -30 log_ntuple.txt; exit 1; }
echo "cms steps done $TAG"
