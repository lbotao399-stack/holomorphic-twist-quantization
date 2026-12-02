#!/bin/sh
# One engine process at a time; peak RSS of each run in out/*.time (measured: < 0.1 GB per run).
cd "$(dirname "$0")"
for spec in "$@"; do
  set -- $(echo "$spec" | tr ',' ' ')
  tag="kern_$1_$2_$3"
  /usr/bin/time -l python3 kernels.py "$1" "$2" "$3" > "out/$tag.log" 2> "out/$tag.time"
  echo "$tag $(grep 'maximum resident' out/$tag.time)"
done
