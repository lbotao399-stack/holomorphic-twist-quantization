#!/bin/bash
# sequential engine jobs (one at a time): wait for a running job, then g2 A, g2 B, g3 B
cd "$(dirname "$0")"
while kill -0 $1 2>/dev/null; do sleep 5; done
./guard.sh g2_0_- 2 0 -
./guard.sh g2_-_0 2 - 0
./guard.sh g3_-_0 3 - 0
echo chain-done >> out/chain.log
