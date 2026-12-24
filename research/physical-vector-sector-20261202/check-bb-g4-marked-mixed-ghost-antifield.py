#!/usr/bin/env python3
"""Direct one-loop g^4 marked bb gauge ghost, gluino antifield, two-vector tensor."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
from pathlib import Path
import json

import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
T=SourceFileLoader("marked_minus",str(H/"check-bb-g3-marked-minus-antifield-tensor.py")).load_module()
B,C,M,U,R,E=T.B,T.C,T.M,T.U,T.R,T.E
EXT=[(f,j,"CDEG"[j]) for j,f in enumerate(("c","D","V","V"))]
PROBES=C.PROBES[4]
TR=SourceFileLoader("one_cycle_traces",str(H/"bmhv-one-cycle-quartic-traces.py")).load_module()
CACHED={}
PROBE_TRACE=S.Matrix([[C.trace(t,w) for w in C.WORDS[4]] for t in PROBES])
assert PROBE_TRACE.det()==2


@lru_cache(None)
def color(key):
    # A second contraction sums each pair of internal adjoint labels
    # with einsum rather than iterating over probe-specific assignments.
    fs,ds=key
    C.incidences(key,4)
    names={x:i for i,x in enumerate("CDEG")}
    args=[]
    f=np.array([C.structure(*(j+1 for j in t)) for t in product(range(3),repeat=3)],dtype=np.int64).reshape((3,)*3)
    for fac,tensor in [(x,f) for x in fs]+[(x,np.eye(3,dtype=np.int64)) for x in ds]:
        args.extend([tensor,[names.setdefault(x,len(names)) for x in fac]])
    out=np.einsum(*args,[0,1,2,3],optimize=True)
    probes=C.weights(key,4)
    assert tuple(out[tuple(x-1 for x in i)] for i in PROBES)==probes
    for a,b,c,d in product(range(3),repeat=4):
        assert out[a,b,c,d]==(probes[0]*int(a==b and c==d)+
                              probes[1]*int(a==c and b==d)+
                              probes[2]*int(a==d and b==c)),key
    length,abc=TR.coeffs(key)
    assert list(PROBE_TRACE*S.Matrix(abc))==list(probes), (key,abc,probes)
    CACHED[key]=(length,abc)
    return probes,abc


def stages(j,mark):
    import run_ff as F
    src=C.A.contract_source(F.RS.operators()["ff"]["E" if mark=="operator" else "O"])
    fixed=(C.A.U.jgauge(j),)+((M.delta0(),) if mark=="bulk" else ())
    room=4-sum(v.order for v in fixed)
    seqs=set()
    for n in range(room+1):
        for tail in product(F.ORD,repeat=n):
            if sum(v.order for v in tail)<=room:
                seqs.update(permutations((*fixed,*tail)))
    for seq in sorted(seqs,key=lambda ss:tuple(v.name for v in ss)):
        want=4-sum(v.order for v in seq)
        ts=[t for t in src.terms if t.order==want]
        if ts:
            yield B.Vertex(src.name,ts,0),seq


def calculate(j,mark):
    rows=[]
    for src,seq in stages(j,mark):
        prm=R(M.Model,E["Parameters"](4,0))
        uv=R(M.Model,B.Engine(4,0))
        tabs=[S.zeros(4) for _ in PROBES]
        trace_tabs=[S.zeros(4) for _ in TR.WORDS]
        counts=[0,0]
        def attach(*args):
            prm.store={};uv.store={}
            R.evaluate(prm,*args)
            E["attach"](uv,*args)
            data=T.entries(prm)
            assert data==T.entries(uv),(j,mark,seq,args[0])
            counts[0]+=1
            counts[1]+=bool(data)
            for (_,key,ex,n,ij),value in data.items():
                assert n>=1 and not any(ex) and len(ij)==2
                if n==1:
                    probes,abc=color(key)
                    for tab,w in zip(tabs,probes):tab[ij]+=-2*w*value
                    for tab,w in zip(trace_tabs,abc):tab[ij]+=-2*w*value
        prm.evaluate=attach
        prm.run(src,seq,EXT,order=4)
        if counts[0]:
            rows.append({"source_terms":[t.name for t in src.terms],
                         "vertices":[v.name for v in seq],"wick":counts[0],
                         "nonzero_before_color":counts[1],
                         "signed_engine_trace_entries":[[k,i,j,str(a[i,j])] for k,a in enumerate(trace_tabs)
                                                         for i,j in product(range(4),repeat=2) if a[i,j]]})
            assert all(PROBE_TRACE*S.Matrix([a[i,j] for a in trace_tabs])==S.Matrix([a[i,j] for a in tabs])
                       for i,j in product(range(4),repeat=2))
    return rows


def main():
    rows=[]
    for j in range(4):
        graphs={m:calculate(j,m) for m in ("operator","bulk")}
        tabs=[S.zeros(4) for _ in TR.WORDS]
        for rs in graphs.values():
            for rec in rs:
                for k,i,l,value in rec["signed_engine_trace_entries"]:
                    tabs[k][i,l]+=S.sympify(value)
        assert not graphs["bulk"]
        assert sum(a["wick"] for a in graphs["operator"])==1032
        assert all(a==S.zeros(4) for a in tabs),(j,tabs)
        if j==1:
            assert any(r["signed_engine_trace_entries"] for r in graphs["operator"])
        print(j, [sum(a["wick"] for a in rs) for rs in graphs.values()],tabs,flush=True)
        rows.append({"engine_antifield_component":j,"packets":graphs,
                     "signed_engine_trace_tensors":[list(map(str,a)) for a in tabs]})
    out={"ordinary_Ward_used_as_input":False,"attachments_checked_by_two_integrations":True,
         "all_81_exterior_SU2_colors_checked_per_color_key":True,"color_probes":PROBES,
         "trace_words":TR.WORDS,
         "color_graphs":[[k,*v] for k,v in sorted(CACHED.items())],
         "number_of_checked_color_keys":color.cache_info().currsize,"results":rows}
    (H/"out/bb-g4-marked-mixed-ghost-antifield.json").write_text(json.dumps(out,indent=2)+"\n")

if __name__=="__main__":main()
