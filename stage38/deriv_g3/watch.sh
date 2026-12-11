#!/bin/bash
# memory watchdog for an already running engine process: kill it above 3 GB resident
pid=$1; log=$2
while kill -0 $pid 2>/dev/null; do
  rss=$(ps -o rss= -p $pid 2>/dev/null | tr -d ' ')
  [ -n "$rss" ] && echo "$(date +%s) $rss" >> $log
  if [ -n "$rss" ] && [ "$rss" -gt 3000000 ]; then echo "KILLED rss=$rss" >> $log; kill $pid; fi
  sleep 5
done
