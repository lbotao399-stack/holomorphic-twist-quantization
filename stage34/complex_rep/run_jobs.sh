#!/bin/bash
# Stage 34 / complex_rep: run engine jobs ONE AT A TIME (memory rule of the brief), each under /usr/bin/time -l.
# usage: run_jobs.sh JOBFILE        each line: "<script> <args...>", e.g. "cr_kernels.py 2 3 g - be -"
cd "$(dirname "$0")"
mkdir -p out/logs
while read -r line; do
  [ -z "$line" ] && continue
  case "$line" in \#*) continue;; esac
  tag=$(echo "$line" | tr ' /' '__')
  /usr/bin/time -l python3 $line > "out/logs/${tag}.log" 2> "out/logs/${tag}.time"
  echo "done: $line | $(grep 'maximum resident' "out/logs/${tag}.time") | $(grep ' real' "out/logs/${tag}.time")" >> "out/logs/$(basename "$1").done"
done < "$1"
echo "ALL DONE $1" >> "out/logs/$(basename "$1").done"
