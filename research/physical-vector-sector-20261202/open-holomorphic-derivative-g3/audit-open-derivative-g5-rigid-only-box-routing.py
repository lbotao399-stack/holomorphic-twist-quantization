#!/usr/bin/env python3
"""Trace rigid-only residual box labels to original legs without scalar aliasing."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations,permutations
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
def load(n):
    return SourceFileLoader(n.replace("-","_"),str(H/(n+".py"))).load_module()
T=load("check-open-derivative-g5-transfer-master-labels")
O=load("check-open-derivative-g5-outgoing-route-geometry")

def main():
    p=ArgumentParser()
    for n in ("trace","census","rigid","out"):p.add_argument(n,type=Path)
    a=p.parse_args()
    t=json.loads(a.trace.read_text())["trace"]
    selected={k for k,v in t.items() if set(v["packet_coefficients"])=={"rigid_outgoing"}}
    assert len(selected)==4
    census=json.loads(a.census.read_text())
    mom=tuple(map(tuple,census["external_momenta"]))
    complete=json.loads(a.rigid.read_text())
    values={}
    for route,_,bar,*_ in complete["rows"]:
        route=tuple(map(tuple,route))
        expr=S.sympify(bar)
        for k in sorted(selected):
            value=expr.coeff(S.Symbol(k))
            if value:values[k,route]=value/4
    for k in sorted(selected):
        assert sum(v for (l,_),v in values.items() if l==k)==S.sympify(t[k]["literal_sum"])
    words=defaultdict(set)
    for w,power,arity,patterns in census["census"]["rigid"]["rows"]:
        for profile in patterns:
            for order in permutations(range(len(mom))):
                e=[];r=[T.ZERO];start=0
                for i,n in enumerate(profile):
                    slots=tuple(sorted(order[start:start+n]));start+=n
                    e.append(slots)
                    if i:
                        step=tuple(sum(mom[k][j] for k in slots) for j in range(4))
                        r.append(T.plus(r[-1],step))
                assert start==len(mom)
                route=tuple(sorted(r,key=lambda x:(any(x),x)))
                for k in selected:
                    if (k,route) in values:
                        words[k,route].add((tuple(w),tuple(e)))
    assert words.keys()==values.keys()
    output={}
    for k in sorted(selected):
        d=[]
        for l,r in sorted(values):
            if l!=k:continue
            words_here=words[l,r]
            d.append({"route":r,"literal_coefficient":str(values[l,r]),
                      "outgoing_insertion_external_leg_candidates":sorted({e[0] for w,e in words_here}),
                      "candidate_ordered_words_and_slots":sorted(words_here)})
        output[k]={"literal_ward_coefficient":t[k]["literal_sum"],"sources":d}
        print(k,[(x["outgoing_insertion_external_leg_candidates"],x["literal_coefficient"]) for x in d],flush=True)
    a.out.write_text(json.dumps(output,indent=1)+"\n")

if __name__=="__main__":
    main()
