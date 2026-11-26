#!/bin/bash
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh >/dev/null 2>&1
cd /afs/cern.ch/work/j/jinw/public/Instanton_LRG/InstantonGenSD/validation/gapsurv
for M in 20 50 100; do for st in 1 2; do echo "$M $st"; done; done | xargs -P 3 -L 1 bash -c 'python3 dynS2.py $0 $1 100000 $((1000+${0}+${1})) > dyn_M$0_st$1.log 2>&1; grep "^M " dyn_M$0_st$1.log'
echo ALLDONE
