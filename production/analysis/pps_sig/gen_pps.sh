#!/bin/bash
# InstantonGenSD in narrow xi slices covering the 2017 PPS acceptance (+ one low-xi reference), 4 mass bins, both sides.
source /cvmfs/sft.cern.ch/lcg/views/LCG_106/x86_64-el9-gcc13-opt/setup.sh >/dev/null 2>&1
G=/afs/cern.ch/work/j/jinw/public/Instanton_LRG/InstantonGenSD/InstantonGenSD
cd /afs/cern.ch/work/j/jinw/public/Instanton_LRG/production/analysis/pps_sig
run() { $G sqrts=13000 xPlo=$1 xPhi=$2 Mmin=$3 Mmax=$4 S2=0.1 orient=both nev=$5 seed=$6 out=$7 > $7.gen.txt 2>&1; }
export -f run; export G
{
i=0
for x in "0.0200 0.0282" "0.0282 0.0398" "0.0398 0.0562" "0.0562 0.0794" "0.0794 0.1122" "0.1122 0.1585" "0.1585 0.2239" "0.001778 0.003162"; do
  set -- $x; j=0
  for m in "20 30" "30 45" "45 70" "70 150"; do set -- $x $m; echo "$1 $2 $3 $4 400 $((60000+10*i+j)) s_x${i}_m${j}"; j=$((j+1)); done; i=$((i+1))
done
} | xargs -P 3 -L 1 bash -c 'run "$@"' _
echo done
