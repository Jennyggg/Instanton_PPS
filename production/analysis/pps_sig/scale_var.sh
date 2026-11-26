#!/bin/bash
# re-hadronise reference low-xi (x7) and PPS (x4) samples with MPI/shower scale variations; 150 events per side per tag
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh >/dev/null 2>&1
cd /afs/cern.ch/work/j/jinw/public/Instanton_LRG/production/analysis/pps_sig
jobs=()
for t in s_x7_m0 s_x7_m1 s_x7_m2 s_x7_m3 s_x4_m0 s_x4_m1 s_x4_m2 s_x4_m3; do
  jobs+=("$t||_vnom|rho" "$t||_vscM|M" "$t|MultipartonInteractions:pTmaxMatch = 2|_vmpi|rho")
done
printf '%s\n' "${jobs[@]}" | xargs -P 3 -I{} bash -c 'IFS="|" read t ex suf sm <<< "{}"; SCALUP_MODE=$sm EXTRA="$ex" SUFFIX=$suf python3 had_pps.py $t 150 > $t$suf.had.log 2>&1; tail -1 $t$suf.had.log'
echo ALLDONE
