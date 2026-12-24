#!/usr/bin/env python3
"""Assemble ordinary barred source partners and separate local hat/marked rows."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import math
import sys
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
P=SourceFileLoader("partners",str(d/"check-open-derivative-barred-partners.py")).load_module()
I,G,U,A,O=P.I,P.G,P.U,P.A,P.O

def read(out,f):
    return U.U.read(out/f)

def mark(out,sub=None):
    data={}
    for color,poly in json.loads((out/"relative-general-exterior-polynomial.json").read_text()):
        color=tuple(tuple(map(tuple,g)) for g in color)
        assert color not in data
        data[color]=S.sympify(poly)
    v=U.evaluate(data,G.COLOR)
    return v if sub is None else S.nsimplify(v.xreplace(sub))

def hats(out,sub,var):
    locations={
        "plain":"open-relative-vvv/hat-{m}-partial.json",
        "connection":"open-relative-vvv/hat-{m}-connection.json",
        "anti":"open-relative-incoming-antifield-hat/{m}.json",
        "rigid":"open-relative-outgoing-hat/{m}-rigid.json",
        "gauge":"open-relative-outgoing-hat/{m}-gauge.json",
    }
    values={}
    for mode,location in locations.items():
        raw=read(out,location.format(m="taylor"))
        assert raw==read(out,location.format(m="simplex")),mode
        value=U.evaluate(O.unpack_table(raw),G.COLOR)
        if mode in ("plain","connection"):
            value=-2*value.xreplace(var)
        if mode=="anti":
            value=value.xreplace({A.LEGS[0]["D"]:A.equation()})
        values[mode]=S.expand(value) if sub is None else S.nsimplify(value.xreplace(sub))
    assert not read(out,"open-relative-incoming-antifield-hat/lower-taylor.json")
    assert not read(out,"open-relative-incoming-antifield-hat/lower-simplex.json")
    return values

def bubbles(sample,sub):
    q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
    l=A.LEGS[0]["L"]
    v2=A.LEGS[2]["V"]
    a=q[0]+p1[0]
    b=p2[0]
    E1=p1[1]*l[2]-p1[0]*l[3]
    Eq=q[1]*l[2]-q[0]*l[3]
    F2=p2[1]*v2[0]-p2[0]*v2[1]
    log_q=3*F2*(2*q[0]*E1-3*p1[0]*Eq)/8
    log_qp=-3*F2*(3*a-2*b)*E1/8
    local=-3*F2*((q[0]+3*p1[0]-2*b)*E1+3*p1[0]*Eq)/4
    bulk=3*(a-b)*E1*F2/2
    coefficients=tuple(S.nsimplify(z.xreplace(sub)) for z in (log_q,log_qp,local,bulk))
    q,p1,_=np.array(sample,dtype=int)
    return coefficients,(int(q@q),int((q+p1)@(q+p1)))

def main():
    out,series=map(Path,sys.argv[1:3])
    _,var=P.substitutions(G.SAMPLES[0])
    hats_full=hats(out,None,var)
    v1,p1=A.LEGS[1]["V"],A.LEGS[1]["p"]
    longitudinal=dict(zip(v1,p1))
    hats_long={k:S.expand(v.xreplace(longitudinal)) for k,v in hats_full.items()}
    print("hat monomial counts, arbitrary second polarization",{
        k:len(S.Add.make_args(v)) if v else 0 for k,v in hats_long.items()},flush=True)
    marked_full=mark(out)
    q,p1,p2=[A.LEGS[j]["p"] for j in range(3)]
    l,v2=A.LEGS[0]["L"],A.LEGS[2]["V"]
    E1=p1[1]*l[2]-p1[0]*l[3]
    Eq=q[1]*l[2]-q[0]*l[3]
    F2=p2[1]*v2[0]-p2[0]*v2[1]
    b=p2[0]
    local_hat=F2*((13*q[0]+5*p1[0]-8*b)*E1-33*p1[0]*Eq)/64
    local_mark=-F2*((14*q[0]+13*p1[0]-15*b)*E1+9*p1[0]*Eq)/8
    assert not hats_long["anti"]
    h=hats_long
    assert S.expand(h["connection"]-h["rigid"]+p1[0]*F2*(2*Eq+E1)/8)==0
    assert S.expand(h["plain"]+h["connection"]-h["rigid"]-h["gauge"]-local_hat)==0
    assert S.expand(marked_full.xreplace(longitudinal)-local_mark)==0
    print("Exact symbolic local hat and marked identities pass.",flush=True)
    momentum_symbols=sum((tuple(A.LEGS[j]["p"]) for j in range(3)),())
    y=S.Symbol("z_dilate")
    scaling={p:y*p for p in (*momentum_symbols,*v1)}
    for p in [*hats_full.values(),marked_full]:
        assert S.expand(p.xreplace(scaling)-y**3*p)==0
    for s,sample in enumerate(G.SAMPLES):
        sub,var=P.substitutions(sample)
        (c,d,e,bulk),scales=bubbles(sample,sub)
        total=[complex(e+c*S.log(S.Integer(mu)/scales[0])+d*S.log(S.Integer(mu)/scales[1])) for mu in (1,2)]
        pole_hi=S.Integer(0)
        additions=[0j,0j]
        maximum=0.
        graphs=0
        for f in sorted(series.glob(f"*-{s}-*.json")):
            sign=-1 if f.name.startswith(("rigid-","gauge-")) else 1
            for rt,_,_,terms in json.loads(f.read_text()):
                routes=tuple(tuple(map(int,p)) for p in np.array(rt)@sample)
                assert len(set(routes))>1,(f,rt)
                fam=I.moments(terms,len(routes))
                pole_hi+=sign*I.exact_pole(routes,fam)
                for j,mu in enumerate((1,2)):
                    _,sections=I.integrate(routes,fam,36,mu)
                    additions[j]+=sign*sum(sections.values())
                alt=I.duffy(routes,fam,240,1)
                maximum=max(maximum,abs(sum(alt.values())-sum(I.integrate(routes,fam,36,1)[1].values())))
                graphs+=1
        assert graphs==26
        assert maximum<1e-7
        named=sum(sign*P.reference(out,k,n,sample)
                  for k,sign in zip(("plain","connection","anti","rigid","gauge"),(1,1,1,-1,-1))
                  for n in (3,4))
        assert S.simplify(pole_hi-named)==0
        pole=S.simplify(c+d+pole_hi)
        assert S.simplify(pole+bulk)==0,(s,pole,bulk)
        values=[a+b for a,b in zip(total,additions)]
        assert abs(values[1]-values[0]-complex(pole)*math.log(2))<2e-7
        hats_all={k:S.nsimplify(v.xreplace(sub)) for k,v in hats_full.items()}
        hat=S.simplify(sum(hats_all[k] for k in ("plain","connection","anti"))-hats_all["rigid"]-hats_all["gauge"])
        marked=S.nsimplify(marked_full.xreplace(sub))
        print("sample",s,"scales",scales)
        print("barred bubble logarithm coeffs, constant",c,d,e)
        print("barred bubble, higher @ mu^2=1",total[0],additions[0])
        print("barred source exact pole, opposite bulk",pole,bulk)
        print("barred source @ mu^2=1, 2",*values)
        print("hatted unmarked families, signed sum",hats_all,hat)
        print("marked local amplitude",marked,flush=True)

if __name__=="__main__":
    main()
