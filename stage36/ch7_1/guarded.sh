#!/bin/bash
# Run one job with a memory guard (brief: <= 1.5 GB resident, one heavy process; wait while free memory < 25 %).
# Usage: guarded.sh <logname> <command...>     (log: out/<logname>.log, timing: out/<logname>.time)
cd "$(dirname "$0")"
name="$1"; shift
while true; do
  free=$(memory_pressure | awk -F': ' '/free percentage/ {gsub("%","",$2); print $2}')
  if [ "${free:-0}" -ge 25 ]; then break; fi
  echo "waiting: free ${free}%" >> "out/${name}.log"; sleep 30
done
/usr/bin/time -l "$@" > "out/${name}.log" 2> "out/${name}.time" &
tpid=$!
while kill -0 $tpid 2>/dev/null; do
  child=$(pgrep -P $tpid | head -1)
  if [ -n "$child" ]; then
    rss=$(ps -o rss= -p "$child" 2>/dev/null | tr -d ' ')
    if [ -n "$rss" ] && [ "$rss" -gt 1480000 ]; then
      echo "GUARD: killed at ${rss} kB" >> "out/${name}.log"; kill "$child"
    fi
  fi
  sleep 5
done
wait $tpid
