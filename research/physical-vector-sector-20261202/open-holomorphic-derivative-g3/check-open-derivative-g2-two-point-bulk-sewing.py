#!/usr/bin/env python3
"""Sew the two independently computed bulk form factors into the relative source."""
import itertools as it
import json
from pathlib import Path

import numpy as np
import sympy as S

G = __import__("replay-open-derivative-g2-incoming-gluino-antifield")
L, M, P = G.W.L,G.M,G.P
A = S.Matrix([[P.number(complex(z)) for z in row] for row in L.A4])
HERE = Path(__file__).resolve().parent
EPS = S.LeviCivita


def raw_rigid(j):
    """Convert the ordered V‡, gluino coefficient to the rigid variation."""
    e = S.eye(4)[:,j]
    # The BV term is R(V) V‡, so V‡-first order produces the negative.
    return -A.T @ S.Matrix((0,0,e[3],-e[2]))


def raw_euler(p,j):
    """First fermion derivative of the ordered Majorana self-energy."""
    h = A @ (-S.Matrix(p))
    e = S.eye(4)[:,j]
    def half(x,y):
        return -x[2]*y[1]*h[1]+x[2]*y[0]*h[3]+x[3]*y[1]*h[0]-x[3]*y[0]*h[2]
    return S.Matrix([half(S.eye(4)[:,k],e)+half(e,S.eye(4)[:,k]) for k in range(4)])


def tree(kinds,mom,pol,colors):
    ans = S.S.Zero
    src = G.src("D" in kinds,0,"partial")
    for t in src.terms:
        for pm in it.permutations(range(2)):
            if tuple(s.f for s in t.slots)!=tuple(kinds[j] for j in pm):
                continue
            z = dict(A=colors[0],B=colors[1])
            z.update({slot.col:colors[2+pm[i]] for i,slot in enumerate(t.slots)})
            assert all(row[0]=="d" for row in t.colour)
            if any(z[x]!=z[y] for _,x,y in t.colour):
                continue
            x=t.tensor
            for i,slot in enumerate(t.slots):
                y=pol[pm[i]]
                x=np.tensordot(x,np.array(y,dtype=complex).ravel(),axes=(0,0)) if slot.axis() else x*complex(y)
            for j in t.mom_slots:x=np.tensordot(x,np.asarray(mom[pm[j]]),axes=(0,0))
            ans+=P.number(complex(x))
    return S.expand(ans)


def outgoing(p,q,v,spin,colors):
    """Evaluate the independent outgoing amplitudes, signed source units."""
    a,b,c,d=colors
    diagonal=lambda i,j: sum(EPS(i,m,n)*EPS(j,m,n) for m,n in it.product(range(1,4),repeat=2))
    c1=diagonal(a,c)*int(b==d)-diagonal(b,c)*int(a==d)
    c2=sum(EPS(a,d,m)*EPS(b,c,m)-EPS(a,c,m)*EPS(b,d,m) for m in range(1,4))
    rigid_color,gauge_color=-c1+c2,c1+c2
    ps,qs,vs=(A@S.Matrix(r) for r in (p,q,v))
    amp=S.I*(ps[1] if spin==2 else -ps[0])*(qs[1]*vs[0]-qs[0]*vs[1])
    pr=rigid_color*amp*ps[0]/6
    pg=gauge_color*amp*(-ps[0]/6+qs[0]/4)
    # Finite pieces with the common scale logarithm removed.
    fr=5*pr/3
    fg=gauge_color*amp*(-13*ps[0]/36+qs[0]/2)
    return tuple(map(S.expand,(pr,pg,fr,fg)))


def outgoing_tables(p,q,v,spin,labels,rigid,gauge):
    """Read the independent graph/color polynomials before imposing the probe."""
    colors=dict(zip("ABCD",labels))
    subs=dict(zip(L.LEGS[0]["L"],S.eye(4)[:,spin]))
    for j,z in enumerate((p,q)):
        subs.update(zip(L.LEGS[j]["p"],A@S.Matrix(z)))
    subs.update(zip(L.LEGS[1]["V"],A@S.Matrix(v)))
    def item(t,field,key=None):
        return S.expand(sum(P.color(L.ck_load(color),colors)*S.sympify(val if key is None else val[key]).xreplace(subs)
                            for r in t[field].values() for color,val in r.items()))
    assert not gauge["endpoint"]
    assert item(rigid,"residue","fin")==0
    return (item(rigid,"residue","pole"),item(gauge,"residue","pole"),item(rigid,"constant"),
            S.expand(item(gauge,"constant")+item(gauge,"residue","fin")+
                     item(gauge,"reciprocal")/sum(x*x for x in p)))


def run():
    p_sym=S.symbols("p:4")
    for spin in (2,3):
        assert all(S.expand(x)==0 for x in raw_euler(p_sym,spin)-G.euler(p_sym,spin))
        assert raw_rigid(spin)==S.Matrix([P.number(complex(x)) for x in M.QV_bar_spinor()[:,spin]])
    ref=json.loads((HERE/"out/open-relative-g2-incoming-ward-assembly.json").read_text())
    rigid=json.loads((HERE/"out/open-relative-rigid-g2-bubbles.json").read_text())
    gauge=json.loads((HERE/"out/open-relative-gauge-g2-repeated.json").read_text())
    output=[]
    for row in ref:
        p,q=row["momenta_gluino_then_vector"]
        v=row["vector_polarization"]
        colors=row["colors_inputs_gluino_vector"]
        spin=row["dotted_component"]+1
        c=colors[2]
        cadj=sum(EPS(c,j,k)**2 for j,k in it.product(range(1,4),repeat=2))
        assert cadj==2
        rv=tree(("V","V"),(p,q),(cadj*raw_rigid(spin),v),colors)
        ev=tree(("D","V"),(p,q),(cadj*raw_euler(p,spin)[M.CV.L_MINUS],v),colors)
        assert rv != 0 and rv+ev==0
        bulk_constant=2*rv+ev
        pr,pg,fr,fg=outgoing(p,q,v,spin,colors)
        assert (pr,pg,fr,fg)==outgoing_tables(p,q,v,spin,colors,rigid,gauge)
        pin=S.sympify(row["incoming_pole"])
        assert S.expand(pin+rv+ev-pr-pg)==0,(row,pin,pr,pg)
        incoming_c=S.sympify(row["incoming_total_rational"])
        bare_ward=S.expand(incoming_c+bulk_constant-fr-fg)
        obj={"projection":row,"bulk_rigid_pole":str(rv),"bulk_gluino_pole":str(ev),
             "bulk_rigid_finite_nonlog":str(2*rv),"bulk_gluino_finite_nonlog":str(ev),
             "bulk_total":str(bulk_constant),"out_rigid_pole":str(pr),"out_gauge_pole":str(pg),
             "out_rigid_finite_nonlog":str(fr),"out_gauge_finite_nonlog":str(fg),
             "bare_ward_pole_and_log_coefficient":"0",
             "bare_ward_finite_signed_source":str(bare_ward),
             "bare_ward_finite_literal_relative_b":str(S.expand(-bare_ward/4))}
        output.append(obj)
        print(obj,flush=True)
    (HERE/"out/open-relative-g2-bare-ward-assembly.json").write_text(json.dumps(output,indent=2)+"\n")


if __name__=="__main__":
    run()
