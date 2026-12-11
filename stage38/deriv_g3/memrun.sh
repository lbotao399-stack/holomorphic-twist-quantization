#!/bin/bash
# run one analysis command under /usr/bin/time -l with a 3 GB resident-memory guard (kills it if exceeded)
# usage: memrun.sh <tag> <python script> <args...>    -> out/<tag>.log, out/<tag>.time, out/<tag>.mem
tag=$1; shift
cd "$(dirname "$0")"
/usr/bin/time -l python3 "$@" > out/$tag.log 2> out/$tag.time &
tp=$!
while kill -0 $tp 2>/dev/null; do
  pid=$(pgrep -P $tp | head -1)
  if [ -n "$pid" ]; then
    rss=$(ps -o rss= -p $pid 2>/dev/null | tr -d ' ')
    if [ -n "$rss" ]; then
      echo "$(date +%s) $rss" >> out/$tag.mem
      if [ "$rss" -gt 3000000 ]; then echo "KILLED rss=$rss kB" >> out/$tag.log; kill $pid; fi
    fi
  fi
  perl -e 'select(undef,undef,undef,0.5)'
done
wait $tp
echo "exit $?" >> out/$tag.log
