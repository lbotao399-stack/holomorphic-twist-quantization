#!/bin/bash
# sequential queue (one heavy process at a time); memory measured with /usr/bin/time -l
cd "$(dirname "$0")"
IFS=","; for job in $JOBS; do unset IFS;
  name=$(echo $job | tr ' ' '_')
  echo "START $job $(date +%T)" >> out/queue.log
  /usr/bin/time -l python3 $job > out/$name.stdout 2> out/$name.time
  echo "END $job $(date +%T) rc=$? maxrss=$(grep 'maximum resident' out/$name.time)" >> out/queue.log
done
