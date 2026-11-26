#!/bin/zsh
# lane W2 session 4: engine slot B (one heavy process at a time; memory gate before every run)
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
gate() {
  while true; do
    fp=$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')
    sf=$(sysctl vm.swapusage | awk '{v=$10; gsub("M","",v); print v}')
    if [ "${fp:-0}" -ge 25 ] && [ "$(echo "${sf:-0} >= 512" | bc)" -eq 1 ]; then return 0; fi
    echo "$(date '+%F %T') gate wait free=$fp swapfree=$sf" >> $OUT/w2s4_queueB.log
    sleep 60
  done
}
for job in DE EE_PM; do
  gate; echo "$(date '+%F %T') start $job" >> $OUT/w2s4_queueB.log
  /usr/bin/time -l nice -n 10 python3 -u w2s4_run.py $job 0 1 > $OUT/w2s4_${job}_engine.log 2>&1
  echo "$(date '+%F %T') $job exit $?" >> $OUT/w2s4_queueB.log
done
