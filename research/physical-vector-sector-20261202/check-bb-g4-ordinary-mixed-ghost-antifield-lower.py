#!/usr/bin/env python3
"""Direct nonlinear lower-valence source packets for the g^4 mixed Ward row."""
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json

import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()

T=load("check-bb-g3-ordinary-mixed-ghost-antifield-upper")
A=load("check-bb-g4-ordinary-mixed-ghost-antifield-upper")
J=load("check-bb-g3-ordinary-lower-source")
U,B,L,F=T.U,T.B,T.L,T.F
f=U.C.structure


def setups():
    p,q,r,s=map(np.array,A.P)
    v,w=map(np.array,A.V)
    a,b,e,g=A.COL
    for label,m,n,c,d,v1,v2 in ((2,r,s,e,g,v,w),(3,s,r,g,e,w,v)):
        x=next((i for i in (1,2,3) if f(i,c,a)),None)
        if x:
            yield f"gauge_vector_{label}","VDV",("V","D","V"),(p+m,q,n),(v1,v2),(x,b,d),f(x,c,a)
        x=next((i for i in (1,2,3) if f(b,i,c)),None)
        if x:
            su=2*U.J(1).terms[0].tensor@v1
            yield f"rigid_vector_antifield_{label}","cVdV",("c","Vd","V"),(p,q+m,n),(su,v2),(a,x,d),f(b,x,c)
    x=next((i for i in (1,2,3) if f(i,a,b)),None)
    if x is not None:
        yield "gauge_gluino_antifield","VDV",("V","D","V"),(r,p+q,s),(v,w),(e,x,g),-f(x,a,b)
    x=next((i for i in (1,2,3) if f(i,e,g)),None)
    if x is None:
        return
    a3=np.zeros(4,complex)
    for j in (0,1):
        a3[j]=-2*v@U.J(j).terms[0].tensor@w
    yield "rigid_gluino_pair","cDL",("c","D","L"),(p,q,r+s),(a3,),(a,b,x),f(x,e,g)
    grad=np.array(list(map(complex,J.vector_gradient((-r-s,r,s),(v,w)))))
    yield "euler_vector_pair","cDVd",("c","D","Vd"),(p,q,r+s),(grad,),(a,b,x),f(x,e,g)


def packet(kind,fs,mom,pol,phase):
    ext=[(f,j,"CDE"[j]) for j,f in enumerate(fs)]
    mom=np.array(mom)
    raw=defaultdict(lambda:defaultdict(lambda:defaultdict(complex)))
    local=defaultdict(lambda:[0j,0j])
    counts=defaultdict(Counter)
    for mode,src,seq in T.enumerate_packets(kind,3):
        c=T.Count()
        c.run(src,seq,ext,order=3)
        if not c.n:continue
        counts[mode]["wick"]+=c.n
        counts[mode]["words"]+=1
        a=U.Local(mom,pol,phase)
        a.run(src,seq,ext,order=3)
        local[mode][0]+=a.pole
        local[mode][1]+=a.hat_finite
        z=U.Raw(ext,mom,pol,phase)
        sv,vs=T.barred(src),tuple(map(T.barred,seq))
        if sv.terms and all(v.terms for v in vs):z.run(sv,vs,ext,order=3)
        for rt,g in z.rows.items():
            route=tuple(sorted(tuple(map(int,x)) for x in np.array(rt)@mom))
            for k,w in g.items():raw[mode][route][k]+=w
    rows={}
    for mode,c in sorted(counts.items()):
        pole=finite=S.S.Zero
        shapes=Counter()
        for rt,g in sorted(raw[mode].items()):
            terms=[(k,L.num(w)) for k,w in sorted(g.items()) if w]
            if not terms:continue
            pp,ff=F.reduce(rt,terms)
            pole+=pp
            finite+=ff
            shapes[len(set(rt))]+=1
        pole,finite=map(S.expand,(pole,finite))
        assert pole==L.num(local[mode][0])==finite.coeff(F.LOG)
        rows[mode]={"pole_barred_finite_hat":list(map(str,(pole,finite,L.num(local[mode][1])))),
                    "cycle_routes_by_distinct_denominators":dict(shapes),**c}
    return rows


def main():
    rows={}
    for name,kind,fs,mom,pol,color,s0 in setups():
        sign=s0*f(*color)
        assert sign in (-1,1)
        row=packet(kind,fs,mom,pol,sign)
        print(name,color,sign,{k:(v["pole_barred_finite_hat"][0],v["pole_barred_finite_hat"][2]) for k,v in row.items()},flush=True)
        rows[name]={"momenta":np.array(mom).tolist(),"colors":color,"phase_to_canonical_probe":sign,
                    "unvaried_source_legs":fs,"modes":row}
    total=[S.expand(sum(S.sympify(m["pole_barred_finite_hat"][i])
                        for r in rows.values() for m in r["modes"].values())) for i in range(3)]
    upper=json.loads((A.BASE/"complete-upper.json").read_text())
    assert tuple(map(tuple,upper["momenta"]))==A.P and tuple(upper["colors"])==A.COL
    combined=[S.expand(a+S.sympify(b)) for a,b in zip(total,upper["upper_pole_barred_finite_hat"])]
    def boxes(z):return {s.name for s in z.free_symbols if s.name.startswith("box_")}
    print("lower pole, hat",total[0],total[2], "boxes",len(boxes(total[1])),flush=True)
    print("source subtotal pole, hat",combined[0],combined[2], "boxes",len(boxes(combined[1])),flush=True)
    present=set(upper["full_transfer_box_tags_left"])
    assert boxes(total[1])==present
    assert not (present&boxes(combined[1]))
    assert boxes(combined[1])==set(upper["endpoint_box_tags_left"])
    if A.COL==(1,2,1,2):
        assert combined[0]==combined[2]==0
    result={"momenta":A.P,"vector_polarizations":A.V,"colors":A.COL,
            "marked_used_as_input":False,"packets":rows,
            "lower_pole_barred_finite_hat":list(map(str,total)),
            "source_subtotal_pole_barred_finite_hat":list(map(str,combined)),
            "full_transfer_boxes_after_source_sum":sorted(present&boxes(combined[1]))}
    (A.BASE/"complete-lower.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":main()
