#!/usr/bin/env python3
"""Check open-color formula and independently reduce two barred Laurent probes."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import prod
import argparse
import json
import numpy as np
import sympy as S

HERE=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(HERE/(name+".py"))).load_module()
G=load("replay-open-derivative-gauge-g2-repeated")
F=load("bmhv-routed-finite-masters")
B,MD,R,L,EXT=G.B,G.MD,G.R,G.L,G.EXT
color=G._rigid._color.contract


def sum_part(table, key=None):
    out=defaultdict(lambda:S.S.Zero)
    for row in table.values():
        for c,v in row.items():
            out[L.ck_load(c)]+=S.sympify(v if key is None else v[key])
    return {c:S.expand(v) for c,v in out.items() if S.expand(v)}


def check_formula(d):
    q,p=[L.LEGS[j]["p"] for j in range(2)]
    s,v=L.LEGS[0]["L"],L.LEGS[1]["V"]
    basis={
        ((("A","x0","x1"),("C","x0","x1")),(("B","D"),)):1,
        ((("A","D","x0"),("B","C","x0")),()):1,
        ((("B","x0","x1"),("C","x0","x1")),(("A","D"),)):-1,
        ((("A","C","x0"),("B","D","x0")),()):-1,
    }
    scale=S.expand(sum(x*x for x in L.vec_mu(0,"p")))
    tensor=S.I*(q[1]*s[2]-q[0]*s[3])*(p[1]*v[0]-p[0]*v[1])
    pole,hat,bar,rat=(sum_part(d[m],k) for m,k in
                    (("residue","pole"),("residue","fin"),("constant",None),("reciprocal",None)))
    refs=(-(2*q[0]-3*p[0])/12,(3*q[0]-4*p[0])/24,
          -(16*q[0]-21*p[0])/36,-scale*(q[0]-2*p[0])/24)
    assert not d["endpoint"]
    for table,ref in zip((pole,hat,bar,rat),refs):
        assert table.keys()==basis.keys()
        assert all(S.expand(table[k]-w*tensor*ref)==0 for k,w in basis.items())
    combined=-tensor*(13*q[0]/36-p[0]/2)
    for k,w in basis.items():
        assert S.cancel(hat[k]+bar[k]+rat[k]/scale-w*combined)==0
    return pole,bar,rat,hat


class Numerator(B.Engine):
    def __init__(self,mom):
        super().__init__(2,5)
        self.mom=np.array(mom)
    def momvec(self,mom,axis):
        k,c=mom
        t=super().momvec((k,[0]*2),axis).t
        e=np.asarray(c)@self.mom
        if any(e):t[(0,self.zero_k,self.zero_e)]=e
        return B.PT([axis],t)
    def inv_sq(self,mom):
        return B.PT([],{(1,self.zero_k,self.zero_e):np.array(1.)})
    def uv(self,numerator,hat_rank):
        return {} if hat_rank else numerator.t


class Raw(B.Ring):
    def __init__(self,mom,pol,colors):
        super().__init__(MD.Model,Numerator(mom))
        self.mom,self.pol,self.colors=np.array(mom),pol,colors
        self.rows=defaultdict(lambda:defaultdict(complex))
    def evaluate(self,terms,legs,lines,assign,ext,results):
        r=[[0]*2 for _ in terms]
        for (v,_),j in assign.items():
            if v:
                for l in range(v,len(r)):r[l][j]+=1
        route=tuple(tuple(map(int,x)) for x in np.array(r)@self.mom)
        if len(set(route))<2:return
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        w=color(c[1],self.colors)
        if not w:return
        raw=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,raw)
        for (n,k,e),hs in raw.get(c[1],{}).items():
            assert n==len(r) and not any(e)
            if 0 not in hs:continue
            t=hs[0]
            for pol in self.pol:t=np.tensordot(t,pol,axes=(0,0))
            self.rows[route][k]+=int(w)*t


def number(z):
    return S.Rational(z.real)+S.I*S.Rational(z.imag)


def probe(data,mom,pol,labels):
    a=Raw(mom,pol,dict(zip("ABCD",labels)))
    gg=MD.gaugino_gluon()
    mix=MD.mixing()
    for seq in ([gg,mix],[mix,gg]):a.run(G.gauge_full(),seq,EXT,order=2)
    results=[0,0]
    for rt,row in a.rows.items():
        terms=[(k,number(v)) for k,v in row.items() if v]
        result=F.reduce(rt,terms)
        results=[S.expand(x+y) for x,y in zip(results,result)]
    at={}
    for j,(m,z) in enumerate(zip(mom,pol)):
        d=L.A4@np.asarray(m)
        zz=(z if j==0 else L.A4@np.asarray(z))
        at.update({x:number(complex(v)) for x,v in zip(L.LEGS[j]["p"],d)})
        at.update({x:number(complex(v)) for x,v in zip(L.LEGS[j]["L" if j==0 else "V"],zz)})
    expected=[S.expand(sum(color(k,a.colors)*v.xreplace(at) for k,v in x.items())) for x in data]
    q2=sum(x*x for x in mom[0])
    assert expected[0] and expected[2]
    assert S.expand(results[0]-expected[0])==0
    assert S.expand(results[1]-expected[0]*(F.LOG-S.log(q2))-expected[1]-expected[2]/q2)==0, (results,expected)
    return {"momenta":mom,"polarizations":pol,"colors":labels,"bare_pole_barred_finite":list(map(str,results)),
            "explicit_hat_finite":str(expected[3])}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    d=check_formula(json.loads(a.input.read_text()))
    rows=[probe(d,((1,0,2,1),(2,1,0,-1)),((0,0,1,0),(0,1,1,0)),(1,2,1,2)),
          probe(d,((2,1,-1,1),(1,-1,1,-2)),((0,0,0,1),(1,1,0,1)),(1,2,2,1))]
    a.output.write_text(json.dumps(rows,indent=2)+"\n")
    print(rows)


if __name__=="__main__":
    main()
