#!/bin/bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh >/dev/null 2>&1
cd /afs/cern.ch/work/j/jinw/public/Instanton_LRG/production/analysis/pps_sig
ls s_x?_m?.root | sed 's/.root//' | xargs -P 3 -I{} bash -c 'python3 had_pps.py {} > {}.had.log 2>&1; grep "events" {}.had.log | tail -1'
echo ALLDONE
