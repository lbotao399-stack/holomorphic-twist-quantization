#!/usr/bin/env python3
"""Independent shifted-Gaussian integration and orientation check of three marked triangles."""
import json
import sys
import sympy as sp
from covariant_bb_g3_quadratic_source_box import E, Q, B, C

rigid='--rigid' in sys.argv
base='physical_bulk_g3_rigid_packet_defect' if rigid else 'physical_bulk_g3_ghost_gaugino_defect'
read=lambda tag:json.loads((E.OUT/(base+tag+'.json')).read_text())
a,b=read(''),read('_reverse')
flip={**dict(zip(B,(-x-y for x,y in zip(B,C)))),**dict(zip(Q,(-x for x in Q)))}
checks=0
for k in ('numerators','finite','power'):
    for x,y in ((1,1),(2,3),(3,2)):
        e=sp.sympify(a[k][str(x)]).xreplace(flip)
        # Color parity is -1. Koszul parity is -1 for three odd
        # exterior fields, but +1 for the rigid packet.
        assert sp.expand(e+(1 if rigid else -1)*sp.sympify(b[k][str(y)]))==0
        checks+=1
T=sp.symbols('t0:3')
U=sp.Symbol('u')
shift=[[0]*4,B,[x+y for x,y in zip(B,C)]]
beta=[sum(T[j]*shift[j][d] for j in range(3)) for d in range(4)]
gamma=sum(T[j]*sum(x*x for x in shift[j]) for j in range(3))
mean=dict(zip(Q,[U*x for x in beta]))
def evaluate(ex,j,degree):
    ans=0
    for (*e,m),f in sp.Poly(ex,*T,U).terms():
        if not f: continue
        assert sum(e)-m==degree
        r,l=E.OI.placement(tuple(e),j,m)
        ans+=f*(r+l*E.OI.LOG[2])
    return sp.expand(ans)
for obj in (a,b):
    for j in range(1,4):
        n=sp.sympify(obj['numerators'][str(j)])
        assert sp.Poly(n,*Q).total_degree()<=3
        lap=sum(sp.diff(n,q,2) for q in Q).xreplace(mean)
        f=U**2*n.xreplace(mean)+U**3*lap*(U*sum(x*x for x in beta)-gamma)/4
        p=U**3*lap/4
        assert evaluate(f,j,-2)==sp.sympify(obj['finite'][str(j)])
        assert evaluate(p,j,-3)==sp.sympify(obj['power'][str(j)])
        checks+=2
print('Exact reverse and Gaussian integration checks:',checks)
