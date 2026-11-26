#!/bin/zsh
# lane W2 session 3: engine queue (one heavy process at a time; memory gate before every run)
cd ~/N4_BV_HK2/engine_a/src.nosync
OUT=../out.nosync
gate() {
  while true; do
    fp=$(memory_pressure | awk '/free percentage/ {gsub("%","",$5); print $5}')
    sf=$(sysctl vm.swapusage | awk '{v=$10; gsub("M","",v); print v}')
    if [ "${fp:-0}" -ge 25 ] && [ "$(echo "${sf:-0} >= 512" | bc)" -eq 1 ]; then return 0; fi
    echo "$(date '+%F %T') gate wait free=$fp swapfree=$sf" >> $OUT/w2s3_queue1.log
    sleep 60
  done
}
while kill -0 16704 2>/dev/null; do sleep 20; done
gate; echo "$(date '+%F %T') start PE engine" >> $OUT/w2s3_queue1.log
/usr/bin/time -l nice -n 10 python3 -u w2s3_PE.py engine > $OUT/w2s3_PE_engine.log 2>&1
echo "$(date '+%F %T') PE engine exit $?" >> $OUT/w2s3_queue1.log
gate; echo "$(date '+%F %T') start KX engine" >> $OUT/w2s3_queue1.log
/usr/bin/time -l nice -n 10 python3 -u w2s3_KX.py 4,2,1 > $OUT/w2s3_KX_engine.log 2>&1
echo "$(date '+%F %T') KX engine exit $?" >> $OUT/w2s3_queue1.log
