#!/usr/bin/env python3
"""Direct fixed-probe Taylor-angular integration of the additional upper hatted terms."""
import argparse
import json
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n): return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
T=load("check-open-derivative-g3-lower-hat")
U=load("replay-open-derivative-g3-additional-upper")
C,B,G,L=U.C,T.B,U.G,U.L
D=__import__("run_ff_derivative")

class Engine(T.Engine):
    uv=D.uv_scaled

class Hat(T.Hat):
    def __init__(self,mom,pol,sgn,colors):
        super().__init__(mom,pol,sgn,colors)
        self.E=Engine(mom)

def exact(z):
    parts=[S.Rational(x) for x in (float(z.real),float(z.imag))]
    assert all(t.q<=1024 and not (int(t.q)&(int(t.q)-1)) for t in parts)
    return (parts[0]+S.I*parts[1])/D.ANGULAR_SCALE

def configurations(name):
    mom=np.array(G.MOM)
    pol=tuple(map(np.array,G.POL))
    for tag,src,seq,ext in C.census(box_only=False,barred=False):
        if tag!=name:continue
        for j,(mm,pp,sgn) in enumerate(C.X.partners(name.replace("gauge-","bulk-"),mom,pol[1:],pol[0])):
            colors=G.COLOR if not j else (*G.COLOR[:3],G.COLOR[4],G.COLOR[3])
            yield src,seq,ext,j,mm,pp,sgn*(-1)**j,colors

def calc():
    rows={}
    for name in U.FAMILIES:
        raw=[0j,0j]
        groups=[]
        checks=0
        for src,seq,ext,j,mm,pp,sgn,colors in configurations(name):
            checks+=1
            r=Hat(mm,pp,sgn,colors)
            r.run(src,seq,ext,order=3)
            if any(exact(x) for x in r.results):
                groups.append(dict(source=src.name,vertices=[u.name for u in seq],exchange=bool(j),
                                   pole=str(exact(r.results[0])),hat=str(exact(r.results[1]))))
            raw=[a+b for a,b in zip(raw,r.results)]
        vals=[exact(x) for x in raw]
        exp=json.loads((H/f"out/open-relative-g3-additional-upper/{name}.json").read_text())
        assert vals[0]==S.sympify(exp["pole"]),(name,vals,exp["pole"])
        rows[name]=dict(pole=str(vals[0]),hat=str(vals[1]),runs=checks,groups=groups)
        print(name,checks,len(groups),*vals,flush=True)
    return rows

def marked_projection():
    A=G.A
    m=S.Matrix(L.A4).applyfunc(L.num)
    sub={}
    for j,p in enumerate(G.MOM):
        sub.update(zip(A.LEGS[j]["p"],m*S.Matrix(p)))
    sub.update(zip(A.LEGS[0]["L"],S.Matrix(G.POL[0])))
    for j,v in enumerate(G.POL[1:],1):
        sub.update(zip(A.LEGS[j]["V"],m*S.Matrix(v)))
    colors=dict(zip("ABCDE",G.COLOR))
    z=0
    for c,p in json.loads((H/"out/relative-general-exterior-polynomial.json").read_text()):
        color=tuple(tuple(map(tuple,g)) for g in c)
        z+=G.O.contract(color,colors)*S.sympify(p).xreplace(sub)
    return S.expand(z)

def assemble(rows):
    def read(n): return json.loads((H/f"out/{n}.json").read_text())
    additional=S.expand(sum(S.sympify(v["hat"]) for v in rows.values()))
    ingoing=sum(S.sympify(v["explicit_hat_finite"]) for v in read("open-relative-g3-incoming-generic-probe-amplitudes")["family"].values())
    outgoing=sum(G.R.reference(name,G.COLOR,G.MOM,G.POL,hat=True) for name in ("rigid","gauge"))
    bulk=read("open-relative-g3-ordinary-bulk")
    hbulk=S.sympify(bulk["bulk"][2])
    hlower=S.sympify(read("open-relative-g3-nonlinear-lower-hat")["hat_total"])
    assert S.sympify(bulk["source_plus_bulk_barred"][0])==0
    fbar=S.sympify(bulk["source_plus_bulk_barred"][1])
    hats=S.expand(ingoing+additional+hlower+hbulk-outgoing)
    total=S.expand(fbar+hats)
    marked=marked_projection()
    assert total==marked,(total,marked)
    return dict(marked_projection=str(marked), additional=str(additional),early_upper=str(ingoing),lower=str(hlower),bulk=str(hbulk),
                outgoing_before_subtraction=str(outgoing),all_hats=str(hats),barred_finite=str(fbar),
                summed_ordinary_finite=str(total),literal_relative_two_b=str(-total/4))

if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--assemble-only",action="store_true")
    args=a.parse_args()
    out=H/"out/open-relative-g3-upper-hats.json"
    rows=json.loads(out.read_text())["rows"] if args.assemble_only else calc()
    summed=assemble(rows)
    print(summed,flush=True)
    out.write_text(json.dumps(dict(rows=rows,assembly=summed),indent=2)+"\n")
