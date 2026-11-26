#!/bin/bash
# Feasibility production job (EL9 batch node). Generation with the LCG view (Pythia 8.312), CMSSW steps in cmssw-el7.
# Usage: job.sh sig    <tag> <nev> <seed> <xPlo> <xPhi> <Mmin> <Mmax>   (instanton, both gap sides, MPI via pi stand-in)
#        job.sh mbinc  <tag> <nev> <seed>                               (inclusive inelastic, CP5 + sigmaRefPomP 7, no filter)
#        job.sh mbfilt <tag> <nGenerated> <seed>                        (same, gen filter N_ch>=8 & one HF side empty above 40 GeV: looser than reco HF thresholds ~15-20 GeV)
set -e
KIND=$1; TAG=$2; N=$3; SEED=$4
P=/afs/cern.ch/work/j/jinw/public/Instanton_LRG/production
G=/afs/cern.ch/work/j/jinw/public/Instanton_LRG/InstantonGenSD
EOS=/eos/user/j/jinw/instanton_lrg/feasibility/$KIND
W=${_CONDOR_SCRATCH_DIR:-$PWD}/work_$TAG; mkdir -p $W && cd $W
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh
mkdir -p $EOS
case $KIND in
  sig)
    $G/InstantonGenSD sqrts=13000 xPlo=$5 xPhi=$6 Mmin=$7 Mmax=$8 S2=0.1 orient=both nev=$N seed=$SEED out=lhe > gen.txt
    sed '0,/^2212 990 /s//2212 211 /' lhe_minus.lhe > pi_minus.lhe
    sed '0,/^990 2212 /s//211 2212 /' lhe_plus.lhe > pi_plus.lhe
    $G/test/hadronizeHepMC pi_minus.lhe events_minus.hepmc -1 $SEED > had_minus.txt
    $G/test/hadronizeHepMC pi_plus.lhe events_plus.hepmc -1 $((SEED + 1)) > had_plus.txt
    grep -h "RESULT" had_*.txt; grep "sigma(slice)" gen.txt
    cp lhe.root $EOS/${TAG}_truth.root; cat gen.txt had_minus.txt had_plus.txt | grep -E "sigma|RESULT" > $EOS/${TAG}_gen.txt ;;
  mbinc)
    $G/test/generateMBHepMC events.hepmc $N $SEED 0 1e9 > gen.txt; grep RESULT gen.txt; grep RESULT gen.txt > $EOS/${TAG}_gen.txt ;;
  mbfilt)
    $G/test/generateMBHepMC events.hepmc $N $SEED 8 40 > gen.txt; grep RESULT gen.txt; grep RESULT gen.txt > $EOS/${TAG}_gen.txt ;;
esac
# CMSSW part in EL7 with a CLEAN environment (the LCG view's Python 3.11 variables break CMSSW_10_6's Python 2)
# run a private COPY of the step script: bash reads scripts incrementally, so editing the AFS file while jobs run corrupts them
cp $P/chain/cms_steps_v2.sh $W/cms_steps.sh
env -i HOME=$HOME USER=$USER PATH=/usr/bin:/bin X509_USER_PROXY=$X509_USER_PROXY KRB5CCNAME=$KRB5CCNAME \
  /cvmfs/cms.cern.ch/common/cmssw-el7 -- bash $W/cms_steps.sh $W $TAG
cp $W/miniaodsim.root $EOS/${TAG}_MINIAODSIM.root
cp $W/ntuple.root $EOS/${TAG}_ntuple.root
grep -h "TrigReport Events total" $W/log_*.txt > $EOS/${TAG}_cmssw_summary.txt || true
echo "done $TAG"
