#!/bin/bash
# Stage 36 / ch7_1: the two-loop scans, one process at a time (see README).
cd "$(dirname "$0")"
G=./guarded.sh
$G q_d0_seg1_planeD   python3 scan_marked.py 0     "b,b,b" 1 planeD Pp,R d0bbb 3/11
$G q_d12_seg1_planeD  python3 scan_marked.py 1,2   "b,b,b" 1 planeD Pp,R d12bbb 3/11
$G q_seg2_planeD      python3 scan_marked.py 0,1,2 "b,b,b" 2 planeD Pp,R seg2bbb 3/11
$G q_S_seg1           python3 scan_marked.py 0,1,2 "b,b,b;c,b,b;g,b,be" 1 plane S Sseg1
$G q_S_seg2           python3 scan_marked.py 0,1,2 "b,b,b;c,b,b;g,b,be" 2 plane S Sseg2
echo QUEUE_DONE > out/queue.done
