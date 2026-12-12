#!/usr/bin/env python3
"""Regenerate the explicit-hat finite incoming bb terms with exterior antifields."""
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
import bmhv as B
import model as MD

cv=MD.CV
counts=Counter()
spinors=[sp.Matrix([s[0,a] for s in cv.SIG]) for a in range(2)]
assert all(sp.expand(u.dot(v))==0 for u in spinors for v in spinors)
# X(k) is the linear curvature vector. The rank-two barred moment
# on the hatted box is this zero tensor, before exterior contraction.
X=[u*spinors[1]-v*spinors[0] for u,v in zip(*spinors)]
assert sum((r*r.T for r in X),sp.zeros(4))==sp.zeros(4)

class Angular192(B.Engine):
    def uv(self, polynomial, hat_degree):
        accum={}
        for (den, powers, external), coefficient in polynomial.t.items():
            degree=sum(powers)+hat_degree
            if degree+4!=2*den or any(a%2 for a in powers):
                continue
            weight=192//(1,4,24,192)[degree//2]
            for a in powers:
                weight*=B.dfact(a-1)
            accum[external]=accum.get(external,0)+weight*coefficient
        return accum

class Ring(B.Ring):
    def __init__(self,n,emax):
        super().__init__(MD.Model,Angular192(n_ext=n,emax=emax))
        self.rows={}
    def evaluate(self,terms,legs,lines,assign,external,unused):
        if not any(slot.hat for term in terms for slot in term.slots) and not any(term.hat_mom for term in terms):
            return
        if any((v,si) in assign for v,t in enumerate(terms) for si,_ in t.hat_mom):
            return  # an exterior barred momentum has no hat component
        counts[tuple(t.name for t in terms)]+=1
        label=','.join(t.name for t in terms)+" :: "+str(tuple(sorted(
            (external[j][0]+str(j),v) for (v,s),j in assign.items())))
        r=self.rows.setdefault(label,defaultdict(lambda:defaultdict(dict)))
        super().evaluate(terms,legs,lines,assign,external,r)

sig=np.array([np.array(x.tolist(),dtype=complex) for x in cv.SIG]).reshape(4,4).T
minv=np.linalg.inv(sig)
assert np.array_equal(2*minv,np.round(2*minv))
def dyadic(x):
    q=Fraction(float(x))
    assert q.denominator<=2**16
    return sp.Rational(q.numerator,q.denominator)
def scalar(z):
    return dyadic(z.real)+sp.I*dyadic(z.imag)
def vectors(j,p):
    symbols=sp.symbols(f"{'pp' if p else 'Vp'}{j}_0 {'pp' if p else 'Vp'}{j}_1 "
                       f"{'pm' if p else 'Vm'}{j}_0 {'pm' if p else 'Vm'}{j}_1")
    return [sum(scalar(minv[a,b])*symbols[b] for b in range(4)) for a in range(4)]

def integrate(source,sequences,external,order,emax):
    out={}
    vectors_out=[vectors(j,False) for j,(f,_,_) in enumerate(external) if f=="V"]
    momentum=sum([vectors(j,True) for j in range(len(external))],[])
    spectators=sp.prod(sp.Symbol(f"D{j}") for j,(f,_,_) in enumerate(external) if f=="D")
    for seq in sequences:
        ring=Ring(len(external),emax)
        ring.run(source,seq,external,order=order)
        for key,rows in ring.rows.items():
            values={}
            for colour, tensors in rows.items():
                expr=0
                for powers,barhat in tensors.items():
                    assert 0 not in barhat or not np.any(barhat[0])
                    if 1 not in barhat: continue
                    arr=np.asarray(-2*barhat[1])
                    momentum_monomial=sp.prod(m**e for m,e in zip(momentum,powers))
                    for ix in np.ndindex(arr.shape):
                        expr+=scalar(arr[ix])*momentum_monomial*sp.prod(v[a] for v,a in zip(vectors_out,ix))
                value=sp.expand(spectators*expr/192)
                if value:
                    values[json.dumps(colour)]=str(value)
            if values:
                out["|".join(v.name for v in seq)+" :: "+key]=values
    return out

# The code's inert exterior slot type D denotes a selected antifield component, never the auxiliary field.
spectator=B.Term([B.Slot("D","r")],np.array(1),colour=[("d","r","B")],
                 name="lambda_minus_antifield")
mixed=MD.product(MD.f_part("A"),[spectator],"curvature_times_antifield")
ordinary=MD.product(MD.f_part("A"),MD.f_part("B"),"curvature_squared")
# Literal rigid action vertex: -i (Sigma^{mu nu} xi)_minus g f_{abc} lambda^{ddagger a} V_mu^b V_nu^c.
W=np.array([[-1j*complex(((cv.GAMMA[m]*cv.GAMMA[n]-cv.GAMMA[n]*cv.GAMMA[m])*cv.XI4/4)[cv.L_MINUS])*MD.g
             for n in range(4)] for m in range(4)])
assert np.array_equal(W,-W.T)
rigid=B.Vertex("rigid_minus_antifield",[B.Term([B.Slot("D","a"),B.Slot("V","b"),B.Slot("V","c")],W,
               colour=[("a","b","c")],name="rigid_minus_antifield_barred_curvature")],1)

d=np.eye(4)
quartic=B.Vertex("4g",[B.Term([B.Slot("V",x) for x in "abcd"],
         -0.25*MD.g**2*np.einsum("mr,ns->mnrs",d,d),colour=[("_x","a","b"),("_x","c","d")],
         name="4g_bb")],2)
cubic=MD.three_gluon()
S,Bulk={},{}
for p in (3,):
    external=[("D",0,"C")]+[("V",i,"DE"[i-1]) for i in range(1,p)]
    S[f"g{p}"]=integrate(mixed,[[cubic]] if p==2 else [[quartic],[cubic,cubic]],external,p,3-p)
    sequences=[]
    for n in range(p):
        for vs in itertools.product((cubic,quartic),repeat=n):
            if 1+sum(v.order for v in vs)>p:
                continue
            sequences.extend(vs[:i]+(rigid,)+vs[i:] for i in range(n+1))
    Bulk[f"g{p}"]=integrate(ordinary,sequences,external,p,3-p)
result={"source_antifield":S["g3"],"bulk_antifield":Bulk["g3"],
        "hatted_attachments_before_contraction":{"|".join(k):v for k,v in sorted(counts.items())},
        "box_null_angular_tensor":True}
print(json.dumps(result,indent=2))
