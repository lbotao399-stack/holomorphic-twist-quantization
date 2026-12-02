#!/bin/bash
# Stage 34 / gauge_family driver: ONE engine process at a time, peak RSS recorded with /usr/bin/time -l.
# Usage: ./run_all.sh JOB [JOB ...]   JOB = op:X:dX:Y:dY:theory | s0:X:dX:Y:dY:theory[:cut] | bulk:theory
#                                          | base_op:X:dX:Y:dY:theory | base_s0:X:dX:Y:dY:theory
cd "$(dirname "$0")"
mkdir -p out
for job in "$@"; do
  IFS=: read -r kind a b c d e f <<< "$job"
  free=$(memory_pressure | awk -F': ' '/free percentage/{print $2}' | tr -d '%')
  echo "[$(date +%H:%M:%S)] $job (free ${free}%)"
  case $kind in
    op)   tag="opsig_${a}${b/-/}_${c}${d/-/}_${e}${f:+_${f//[^a-z+]/}}"; cmd=(python3 op_sigma.py "$a" "$b" "$c" "$d" "$e" ${f:+$f}) ;;
    s0)   tag="s0sig_${a}${b/-/}_${c}${d/-/}_${e}${f:+_cut}"; cmd=(python3 s0ct_sigma.py "$a" "$b" "$c" "$d" "$e" ${f:+--cut}) ;;
    bulk) tag="bulksig_${a}"; cmd=(python3 bulk_sigma.py "$a") ;;
    base_op) tag="base_op_${a}${b/-/}_${c}${d/-/}_${e}"; cmd=(python3 base_runs.py op "$a" "$b" "$c" "$d" "$e") ;;
    base_s0) tag="base_s0_${a}${b/-/}_${c}${d/-/}_${e}"; cmd=(python3 base_runs.py s0 "$a" "$b" "$c" "$d" "$e") ;;
    *) echo "unknown job $job"; continue ;;
  esac
  /usr/bin/time -l "${cmd[@]}" > "out/${tag}.log" 2> "out/${tag}.time"
  echo "   $(grep -E 'real' out/${tag}.time | awk '{print $1}') s, $(grep 'maximum resident' out/${tag}.time | awk '{printf "%.0f MB", $1/1e6}')"
done
