#!/bin/zsh
# sequential symbolic runs (one heavy process at a time)
cd "$(dirname $0)"
while pgrep -f "symnum.py 0 " >/dev/null; do sleep 10; done
python3 symnum.py 1 "b,b,b;c,b,b;g,b,be" G0 L0,L3,L4 > out/sym_d1.log 2>&1
python3 symnum.py 2 "b,b,b;c,b,b;g,b,be" G0 L2,L3,L4 > out/sym_d2.log 2>&1
python3 symnum.py 1 "b,b,b" GS L0,L3,L4 >> out/sym_d1.log 2>&1
echo queue done > out/queue.done
