#!/usr/bin/env python3
"""Exact off-shell pole cancellation and finite projection prescription."""
from collections import defaultdict
from pathlib import Path
import itertools as it
import json

import sympy as S

B = __import__("check-open-derivative-g2-two-point-bulk-sewing")
P = __import__("replay-open-derivative-g2-projected-poles")
L = B.L
OUT = Path(__file__).resolve().parent/"out"
EXT = set("ABCD")


def sign(ls, rs):
    assert len(set(ls)) == len(ls) and set(ls) == set(rs)
    return (-1)**sum(ls.index(i)>ls.index(j) for i,j in it.combinations(rs,2))


def color_rows(c):
    """Reduce two-f tensors by antisymmetry and the Jacobi relation only."""
    f, ds=L.ck_load(c)
    if len(f)==2 and not ds:
        pairs=[]
        scalar=1
        for t in f:
            x, = set(t)-EXT
            pair=tuple(sorted(set(t)&EXT))
            scalar*=sign(t,(*pair,x))
            pairs.append((pair,x))
        assert pairs[0][1]==pairs[1][1] and sorted(pairs[0][0]+pairs[1][0])==list("ABCD"),(f,ds)
        key="".join(sum(sorted(k for k,x in pairs),()))
        if key=="ADBC":
            # Jacobi: AB|CD - AC|BD + AD|BC = 0.
            return {"ABCD":-scalar,"ACBD":scalar}
        assert key in ("ABCD","ACBD"),key
        return {key:scalar}
    if len(f)==2 and len(ds)==1:
        ds=tuple(sorted(ds[0]))
        both,sgn=[],1
        for t in f:
            a, = set(t)&EXT
            both.append(a)
            sgn*=sign(t,(a,*sorted(set(t)-EXT)))
        assert set(f[0])-EXT==set(f[1])-EXT and len(set(both)|set(ds))==4,(f,ds)
        return {"C_adj δ"+"".join(sorted(("".join(ds),"".join(sorted(both))))):sgn}
    raise AssertionError(c)


def extract(tab,fn=lambda v:S.sympify(v)):
    acc=defaultdict(lambda:0)
    for graph in tab.values():
        for c,v in graph.items():
            for label,k in color_rows(c).items():
                acc[label]+=k*fn(v)
    return {k:x for k,p in acc.items() if (x:=S.expand(p))}


def total(values):
    a=defaultdict(lambda:0)
    for x in values:
        for k,v in x.items():
            a[k]+=v
    return {k:p for k,x in a.items() if (p:=S.expand(x))}


def graph_transform(name):
    p=L.LEGS[0]["p"]
    q=L.LEGS[1]["p"]
    l=L.LEGS[0]["L"]
    v=L.LEGS[1]["V"]
    vv=B.A.inv()
    pp=vv @ S.Matrix(p)
    qq=vv @ S.Matrix(q)
    pol=vv @ S.Matrix(v)
    if name.startswith("vector vector"):
        row=sum((l[j]*B.raw_rigid(j) for j in (2,3)),S.zeros(4,1))
        sub=dict(zip(L.LEGS[0]["V"],B.A@row))
    elif name[0] in "01":
        j=int(name[0])
        sub={L.LEGS[0]["D"]:S.expand(sum(l[s]*B.raw_euler(pp,s)[j] for s in (2,3)))}
    elif name.startswith("Vd "):
        sub=dict(zip(L.LEGS[1]["Vd"],[-S.expand(qq.dot(qq))*z for z in v]))
    elif name.startswith("cb "):
        sub={L.LEGS[1]["cb"]:-S.I*S.expand(qq.dot(pol))}
    elif name=="gluino gluino":
        return None
    else:
        raise AssertionError(name)
    return lambda z: S.sympify(z).xreplace(sub).subs({l[0]:0,l[1]:0})


def main():
    pp=S.Matrix(S.symbols("p_cart:4"))
    matrix=S.Matrix([[B.P.number(complex(x)) for x in line] for line in B.M.f_part()[0].tensor])
    for spin in (2,3):
        var=B.raw_rigid(spin)
        euler=B.raw_euler(pp,spin)[B.M.CV.L_MINUS]
        assert S.expand((var.T@matrix@pp)[0]+B.P.number(B.M.KS)*euler)==0
    original=json.loads(P.OUT.read_text())
    assert set(original)=={n for n,_ in P.families()}
    assert not original["gluino gluino"]
    sewn={name:extract(tab,f) for name,tab in original.items() if (f:=graph_transform(name)) is not None}
    incoming=total(sewn.values())
    raw=[]
    for key in ("rigid-g2-bubbles","gauge-g2-repeated"):
        data=json.loads((OUT/f"open-relative-{key}.json").read_text())
        raw.append(extract(data["residue"],lambda z:S.sympify(z["pole"])))
    outgoing=total(raw)
    assert incoming==outgoing,(incoming,outgoing)
    pl=L.LEGS[0]["p"]
    qv=L.LEGS[1]["p"]
    l=L.LEGS[0]["L"]
    v=L.LEGS[1]["V"]
    ext=S.I*(pl[1]*l[2]-pl[0]*l[3])*(qv[1]*v[0]-qv[0]*v[1])
    joint=S.expand(ext*(qv[0]/4-pl[0]/3))
    assert outgoing=={"C_adj δACBD":joint,"C_adj δADBC":-joint,"ABCD":S.expand(-ext*qv[0]/4)}
    e,a,b,c,d=S.symbols("epsilon alpha_input alpha_rigid alpha_output alpha_kinetic")
    ms=S.Symbol("MS_constant")
    for k in set(incoming)|set(outgoing):
        u,w=incoming.get(k,0),outgoing.get(k,0)
        assert S.expand(-(u-w)*(1/e+ms))==0
        assert S.expand(-(1-2*e*a)*u/e+(1-2*e*c)*w/e-2*(a-c)*u)==0
    # The separately sewn bulk terms have opposite poles.
    # Unequal evanescent scalars on the two bulk tensor lifts survive.
    R,D=S.symbols("bulk_rigid_pole bulk_gluino_pole")
    assert S.cancel(-(1-2*e*b)*R/e-(1-2*e*d)*D/e-2*(b-d)*R).subs(D,-R).expand()==0
    row=json.loads((OUT/"open-relative-g2-bare-ward-assembly.json").read_text())[0]
    assert S.expand(-S.sympify(row["projection"]["incoming_pole"])/2)==(13-11*S.I)/12
    assert S.expand(-S.sympify(row["bulk_rigid_pole"])/2)==1-2*S.I
    receipt={"nonempty_incoming_families":[k for k,v in sewn.items() if v],
             "open_color_pole_basis":{k:str(v) for k,v in incoming.items()},
             "pole_difference":{},"common_MS_counterterm_bracket":{},
             "finite_shift_if_counterterm_is_minus_pole":
              "2*(alpha_input-alpha_output)*incoming_pole + 2*(alpha_rigid-alpha_kinetic)*bulk_rigid_pole"}
    (OUT/"open-relative-g2-projected-counterterms.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2))


if __name__=="__main__":
    main()
