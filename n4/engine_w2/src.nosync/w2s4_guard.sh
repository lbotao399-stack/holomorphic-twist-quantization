#!/bin/zsh
# usage: w2s4_guard.sh <logfile> <cmd...> : runs cmd with nice 10, memory gate first, kills it if RSS > 950 MB
LOG=$1; shift
while true; do
  fp=$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')
  sf=$(sysctl vm.swapusage | awk '{v=$10; gsub("M","",v); print v}')
  if [ "${fp:-0}" -ge 25 ] && [ "$(echo "${sf:-0} >= 512" | bc)" -eq 1 ]; then break; fi
  echo "$(date '+%F %T') gate wait free=$fp swapfree=$sf" >> $LOG.gate
  sleep 60
done
nice -n 10 "$@" > $LOG 2>&1 &
PID=$!
while kill -0 $PID 2>/dev/null; do
  rss=$(ps -o rss= -p $PID 2>/dev/null | tr -d ' ')
  if [ -n "$rss" ] && [ "$rss" -gt 972800 ]; then
    echo "$(date '+%F %T') GUARD: RSS ${rss} kB > 950 MB, killed" >> $LOG
    kill $PID
  fi
  sleep 5
done
wait $PID
echo "$(date '+%F %T') exit $?" >> $LOG
