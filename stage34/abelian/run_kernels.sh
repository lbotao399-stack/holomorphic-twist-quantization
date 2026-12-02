#!/bin/sh
# One engine process at a time (measured peak RSS ~0.08 GB for gl(2)); waits while free memory < 25 %.
# Usage: sh run_kernels.sh CONFIG [CONFIG ...]   (all 16 ordered letter pairs per config; existing outputs skipped)
cd "$(dirname "$0")"
for cfg in "$@"; do
  for X in c b g be; do
    for Y in c b g be; do
      tag="kern_${X}_${Y}_${cfg}"
      [ -s "out/$tag.json" ] && continue
      while [ "$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')" -lt 25 ]; do sleep 30; done
      /usr/bin/time -l python3 ab_kernels.py "$X" "$Y" "$cfg" > "out/$tag.log" 2> "out/$tag.time"
      echo "$tag $(tail -1 out/$tag.log | cut -c1-160) | $(grep 'maximum resident' out/$tag.time)"
    done
  done
done
