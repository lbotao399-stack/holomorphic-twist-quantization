#!/bin/bash
# fhat fhat operator graphs in the low-memory mode: one colour configuration per process (sequential), then merge.
cd "$(dirname "$0")"
for cfg in 0000 0001 0011 0100 0101 0110 0111 1000 1001 1010 1011 1100 1101 1110 1111; do
  [ -e out/bb_parts/opsig_b_b_matter_cfg$cfg.json ] && continue
  echo "[$(date +%T)] cfg $cfg (free $(memory_pressure | tail -1 | awk '{print $NF}'))"
  OPSIG_CCLEAR=1 OPSIG_CONFIGS=$cfg OPSIG_TAG=_cfg$cfg /usr/bin/time -l python3 op_sigma.py b - b - matter > out/bb_parts/cfg$cfg.log 2> out/bb_parts/cfg$cfg.time
  mv out/opsig_b_b_matter_cfg$cfg.json out/bb_parts/ 2>/dev/null
  echo "   $(grep -E ' real' out/bb_parts/cfg$cfg.time | awk '{print $1}') s, $(grep 'maximum resident' out/bb_parts/cfg$cfg.time | awk '{printf "%.0f MB", $1/1e6}'), $(grep -c Traceback out/bb_parts/cfg$cfg.time) tracebacks"
done
python3 merge_parts.py out/bb_parts/opsig_b_b_matter_cfg*.json
