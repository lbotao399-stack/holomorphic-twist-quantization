#!/usr/bin/env python3
"""Assemble and check the ordinary bulk Ward sum before consulting marked graphs."""
from itertools import combinations
from importlib.machinery import SourceFileLoader
from pathlib import Path
from collections import Counter
import json, argparse, hashlib
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
B=load("replay-open-derivative-g4-ordinary-bulk-endpoints")
V=load("combine-open-derivative-g4-ordinary-vector-levels")
I,F=B.J.I,B.F

def check(rows):
    picked=[]
    for group in rows:
        for size in sorted({len(set(map(tuple,x[0]))) for x in group["routes"]}):
            for rt,p,f,h,cut,terms in group["routes"]:
                r=tuple(map(tuple,rt));u=tuple(dict.fromkeys(r))
                if len(u)!=size or not S.sympify(f):continue
                family=I.moments(tuple((tuple(e),z) for e,z in terms),len(r))
                assert I.exact_pole(r,family)==S.sympify(p)
                d={F.scalar_symbol(v):v for n in (3,4) if n<=size for v in combinations(u,n)}
                expr=S.sympify(f).subs(F.LOG,0)
                checkint=lambda v,k:sum(I.integrate(v,k,42,1)[1].values())
                m={z:checkint(d[z],I.moments([((0,0,0,0),"1")],len(d[z]))) for z in expr.free_symbols}
                err=float(abs(complex(expr.subs(m,simultaneous=True))-checkint(r,family)))
                assert err<1e-8,(r,err)
                picked.append([group["spectator"],group["which"],r,err])
                break
    return picked

def main():
    p=argparse.ArgumentParser()
    p.add_argument("partial_ward",type=Path)
    p.add_argument("endpoints",type=Path)
    p.add_argument("lower",type=Path)
    p.add_argument("result",type=Path)
    p.add_argument("--compare-marked",type=Path)
    a=p.parse_args()
    partial=json.loads(a.partial_ward.read_text())["incoming_minus_both_outgoing"]
    arc=(a.endpoints,a.lower)
    native,lower=(json.loads(q.read_text()) for q in arc)
    first,second=[tuple(map(S.sympify,d["sum"])) for d in (native,lower)]
    rows=native["rows"]+lower["rows"]
    checks=check(rows)
    ordinary=V.add([V.numbers(partial),first,second])
    assert ordinary["pole"]=="0"
    assert not S.sympify(ordinary["barred_finite"]).free_symbols
    assert not S.sympify(ordinary["barred_finite"]).atoms(S.log)
    terms=V.numbers(ordinary)
    literal=S.expand(-(terms[1]+terms[2])/4)
    marked=None
    if a.compare_marked:
        # This independent reference is first read after the ordinary combination.
        m=json.loads(a.compare_marked.read_text())
        assert literal==S.sympify(m["literal"]),(literal,m["literal"])
        marked=str(literal)
    out=dict(endpoint_bulk=V.add([first]),lower_bulk=V.add([second]),
             complete_ordinary_ward=ordinary,literal_before_counterterms=str(literal),
             independently_matched_marked=marked,
             finite_quadrature_checks=checks,source_lanes_sha256=[hashlib.sha256(q.read_bytes()).hexdigest() for q in arc],
             channels=[{k:v for k,v in x.items() if k not in ("records","routes")}|
                 {"cut_checks":dict(Counter(len(set(map(tuple,r[0]))) for r in x["routes"] if r[4] is not None)),
                  "routes":len(x["routes"]),"full_tensor_checks":sum(x[-1][-1] for x in x["records"])} for x in rows])
    a.result.write_text(json.dumps(out,indent=2)+"\n")
    print("Ordinary Ward sum without counterterms:",ordinary)
    print("Literal:",literal,"Matched independent marked:",marked)
    print("Direct finite samples:",len(checks),"maximum error:",max(x[-1] for x in checks),flush=True)
if __name__=="__main__":main()
