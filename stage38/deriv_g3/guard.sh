#!/bin/bash
# run one engine job under /usr/bin/time -l with a 3 GB resident-memory guard (kills the job if exceeded)
# usage: guard.sh <tag> <args to run_pat.py...>
tag=$1; shift
cd "$(dirname "$0")"
/usr/bin/time -l python3 run_pat.py "$@" > out/run_$tag.log 2> out/run_$tag.time &
tp=$!
sleep 2
while kill -0 $tp 2>/dev/null; do
  pid=$(pgrep -P $tp | head -1)
  if [ -n "$pid" ]; then
    rss=$(ps -o rss= -p $pid 2>/dev/null | tr -d ' ')
    if [ -n "$rss" ]; then
      echo "$(date +%s) $rss" >> out/run_$tag.mem
      if [ "$rss" -gt 3000000 ]; then echo "KILLED rss=$rss kB" >> out/run_$tag.log; kill $pid; fi
    fi
  fi
  sleep 5
done
wait $tp
echo "exit $?" >> out/run_$tag.log
