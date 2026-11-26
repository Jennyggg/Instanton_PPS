#!/bin/bash
# Run InstantonGenSD over an x_P range split into equal slices in ln(x_P), and sum the cross sections.
#
#   ./runSlices.sh xPmin xPmax nSlices [key=value ...]
#
# Extra key=value options are passed to every slice (e.g. sqrts=14000 S2=0.1 Mmax=150 nev=10000).
# Cross sections are for a gap on either side (orient=both, the default; pass orient=minus for one side).
# With validate=1 only cross sections are computed (seconds per slice). Otherwise each slice i writes
# <out>_<i>_minus.lhe, <out>_<i>_plus.lhe and <out>_<i>.root (out defaults to "slices"). Each LHE file's
# XSECUP is its own side's cross section: combine all files by weighting the events of each file with
# XSECUP / N_file (unweighted), or by their XWGTUP (weighted=1).
# Each slice gets seed = base seed + i.

if [ $# -lt 3 ]; then sed -n '2,12p' "$0"; exit 1; fi
xmin=$1; xmax=$2; n=$3; shift 3
dir=$(cd "$(dirname "$0")" && pwd)

out=slices; seed=1; validate=0; pass=()
for a in "$@"; do
  case $a in
    out=*) out=${a#out=} ;;
    seed=*) seed=${a#seed=} ;;
    validate=*) validate=${a#validate=}; pass+=("$a") ;;
    *) pass+=("$a") ;;
  esac
done

printf "%-4s %-12s %-12s %-14s %-12s %s\n" "i" "xPlo" "xPhi" "sigma[pb]" "error[pb]" "dsigma/dlnxP[pb]"
total=0; err2=0
for ((i = 0; i < n; i++)); do
  read lo hi dln < <(python3 -c "import math;a,b=math.log($xmin),math.log($xmax);h=(b-a)/$n;print(math.exp(a+$i*h),math.exp(a+($i+1)*h),h)")
  if [ "$validate" = "1" ]; then
    line=$("$dir/InstantonGenSD" xPlo=$lo xPhi=$hi seed=$((seed + i)) "${pass[@]}" 2>&1 | grep "validate: MC ")
    sig=$(echo "$line" | awk '{print $5}'); err=$(echo "$line" | awk '{print $7}')
  else
    line=$("$dir/InstantonGenSD" xPlo=$lo xPhi=$hi seed=$((seed + i)) out=${out}_$i "${pass[@]}" 2>&1 | tee ${out}_$i.log | grep "^sigma(slice)")
    sig=$(echo "$line" | awk '{print $3}'); err=$(echo "$line" | awk '{print $5}')
  fi
  if [ -z "$sig" ]; then echo "slice $i failed (xP $lo-$hi)"; exit 1; fi
  printf "%-4d %-12.5g %-12.5g %-14.5g %-12.3g %.5g\n" $i $lo $hi $sig $err $(python3 -c "print($sig/$dln)")
  total=$(python3 -c "print($total+$sig)"); err2=$(python3 -c "print($err2+$err**2)")
done
python3 -c "import math;print('total sigma(xP in [%g, %g]) = %.5g +- %.2g pb' % ($xmin, $xmax, $total, math.sqrt($err2)))"
