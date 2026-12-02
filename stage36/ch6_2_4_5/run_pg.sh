#!/bin/bash
# Stage 36: graph-by-graph all-order poles, after the other queues
cd "$(dirname "$0")"
while pgrep -f "run_ch62.sh|run_ch64.sh|run_ch65.sh|run_extra.sh" > /dev/null; do sleep 20; done
for spec in "c b - 1" "c b 1 2" "g b - 1"; do
  set -- $spec
  python3 guard.py out/pg_$1${3/-/}_$2${4/-/}.log 1450 -- python3 -u ch62_pergraph.py $1 $2 --dX "${3/-/}" --dY "${4/-/}" --cfg B --theory gauge --no-bubbles
done
echo PG DONE
