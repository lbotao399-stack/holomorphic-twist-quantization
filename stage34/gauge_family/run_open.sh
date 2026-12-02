#!/bin/bash
# Ch6-1 open-index runs (cr_sigma.py), then the deferred op f^f^ run; one engine process at a time.
cd "$(dirname "$0")"
run() {
  local n="cr_$(echo "$*" | tr ' ' '_' | tr -d '-')"
  echo "[$(date +%T)] $* (free $(memory_pressure | tail -1 | awk '{print $NF}'))"
  /usr/bin/time -l python3 cr_sigma.py "$@" > "out/$n.log" 2> "out/$n.time"
  echo "   $(grep -E ' real' out/$n.time | awk '{print $1}') s, $(grep 'maximum resident' out/$n.time | awk '{printf "%.0f MB", $1/1e6}') $(grep -c Traceback out/$n.time) tracebacks"
}
run op g - be - open 0 1 0 1
run op g - be - open 0 0 1 1
run op g - be - open 0 0 0 0
run op g - be - opengauge 0 1 0 0 1 0
run s0 g - be - open 0 1 0 1
run s0 g - be - open 0 0 1 1
run s0 g - be - opengauge 0 1 0 0 1 0
run s0 g - be - open 0 0 0 0
echo "[$(date +%T)] op b - b - matter (free $(memory_pressure | tail -1 | awk '{print $NF}'))"
/usr/bin/time -l python3 op_sigma.py b - b - matter > out/opsig_b_b_matter.log 2> out/opsig_b_b_matter.time
echo "   $(grep -E ' real' out/opsig_b_b_matter.time | awk '{print $1}') s, $(grep 'maximum resident' out/opsig_b_b_matter.time | awk '{printf "%.0f MB", $1/1e6}')"
