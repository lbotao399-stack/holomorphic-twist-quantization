#!/bin/bash
# Stage 36 / Ch6-5 engine check, after the Ch6-2 and Ch6-4 queues (one heavy process at a time)
cd "$(dirname "$0")"
while pgrep -f "run_ch62.sh|run_ch64.sh" > /dev/null; do sleep 20; done
python3 guard.py out/ch65_pac_cycles.log 1450 -- python3 -u ch65_pac_cycles.py
echo CH65 DONE
