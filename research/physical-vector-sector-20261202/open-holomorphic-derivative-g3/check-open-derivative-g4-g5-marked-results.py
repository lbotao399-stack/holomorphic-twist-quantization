#!/usr/bin/env python3
"""Compare raw marked-bin receipts and report the sum by cycle length."""
from collections import defaultdict
import sys
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def summarize(order):
    root=H/"out"/f"open-relative-g{order}-complete-marked"
    a=json.loads(Path(f"{root}-taylor.json").read_text())
    b=json.loads(Path(f"{root}-simplex.json").read_text())
    assert a==b
    sums=defaultdict(lambda:[0,0,S.S.Zero])
    for k,v in a["rows"].items():
        which,src,kind=k.split("/",2)
        key=f"{len(kind.split('/'))+1}-gon/{which}"
        sums[key][0]+=1
        sums[key][1]+=bool(v["assignments"])
        sums[key][2]+=S.sympify(v["finite"])
    for k,v in sorted(sums.items()):
        print(k,*v)
    total=S.expand(sum(v[2] for v in sums.values()))
    assert total==S.sympify(a["total"])
    print("marked signed-source total",total,"literal relative two-b",S.expand(-total/4))
    return dict(cycle_sums={k:[n,m,str(S.expand(v))] for k,(n,m,v) in sorted(sums.items())},
                ordered_rows=a["rows"],total=str(total),literal=str(S.expand(-total/4)))

if __name__=="__main__":
    order=int(sys.argv[1])
    out=H/"out"/f"open-relative-g{order}-complete-marked-verified.json"
    out.write_text(json.dumps(summarize(order),indent=2)+"\n")
