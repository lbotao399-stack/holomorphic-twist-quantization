#!/usr/bin/env python3
"""Four active gluino-momentum samples for the finite Ward contrast."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import math
import itertools
import sys
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
P=SourceFileLoader("partners",str(d/"check-open-derivative-barred-partners.py")).load_module()
W=SourceFileLoader("walk",str(d/"replay-open-derivative-barred-partners.py")).load_module()
I,G=P.I,P.G
C=SourceFileLoader("assembly",str(d/"check-open-derivative-barred-ward-assembly.py")).load_module()

def numerator_shards(root,node,mom):
    for part,ext,src,seq,mode in W.work():
        if len(seq)+1 not in (3,4) or sum(v.order for v in seq)>(2 if part in ("rigid","gauge") else 3):
            continue
        key="-".join([part,str(node),*(v.name for v in seq)])
        dest=root/(key+".json")
        if not dest.exists():
            ring=W.G.Ring(ext,mom,mode)
            ring.run(src,seq,ext,order=3)
            data=[]
            for routing,graphs in sorted(ring.data.items()):
                for (names,placement),tensor in sorted(graphs.items()):
                    terms=[[list(k),str(W.G.L.num(v))] for k,v in sorted(tensor.items()) if abs(v)>1e-12]
                    if terms:
                        data.append([routing,names,placement,terms])
            tmp=dest.with_suffix(".tmp")
            tmp.write_text(json.dumps(data,indent=0)+"\n")
            tmp.replace(dest)
        yield part,json.loads(dest.read_text())

def run(out,root):
    root.mkdir(parents=True,exist_ok=True)
    pools=[[],[],[]]
    poles=[]
    bubbles=[[],[]]
    for s in (-1,0,1,2):
        mom=np.array(((1,s,2,2*s),(0,1,0,2),(1,-1,1,0)))
        mat=S.Matrix(mom)
        assert (mat*mat.T).det()==25
        invariants=[]
        for k in (1,2,3):
            for t in itertools.combinations(range(3),k):
                p=mom[list(t)].sum(axis=0)
                invariants.append(int(p@p))
        assert all(invariants)
        sub,_=P.substitutions(mom.tolist())
        (c,e,f,bulk),scales=C.bubbles(mom.tolist(),sub)
        assert scales==(5*(1+s*s),5*(1+(s+1)**2))
        assert c==3*S.Rational(s,2)-15*S.I/2
        assert e==9*S.Rational(1+s,2)-3*S.I/4
        assert f==9+12*s-33*S.I/2
        for k,mu2 in enumerate((1,2)):
            x,y=map(S.Integer,scales)
            bubbles[k].append(c*S.log(mu2/x)+e*S.log(mu2/y)+f)
        pole=S.Integer(0)
        fin=[0j,0j,0j]
        rows=0
        for part,tab in numerator_shards(root,s,mom):
            sign=-1 if part in ("rigid","gauge") else 1
            for rt,_,_,terms in tab:
                rows+=1
                routes=tuple(tuple(map(int,p)) for p in np.array(rt)@mom)
                fam=I.moments(terms,len(routes))
                pole+=sign*I.exact_pole(routes,fam)
                _,z=I.integrate(routes,fam,38,1)
                _,z2=I.integrate(routes,fam,42,2)
                zD=I.duffy(routes,fam,300,1)
                for j,v in enumerate((z,z2,zD)):
                    fin[j]+=sign*sum(v.values())
        assert S.simplify(pole+c+e+bulk)==0
        named=sum(sign*P.reference(out,mode,m,mom.tolist())
                  for mode,sign in zip(("plain","connection","anti","rigid","gauge"),(1,1,1,-1,-1))
                  for m in (3,4))
        assert S.simplify(pole-named)==0
        assert abs(fin[1]-fin[0]-complex(pole)*math.log(2))<1e-7
        assert abs(fin[0]-fin[2])<1e-6
        assert rows>0
        if s==0:
            assert abs(fin[0]-(-8.323356328060012+8.003487883963153j))<1e-7
        for t,v in zip(pools,fin):
            t.append(v)
        poles.append(pole)
        print(s,invariants,rows,pole,*fin,flush=True)
    def d3(x):
        a,b,c,d=x
        return d-3*c+3*b-a
    assert S.simplify(d3(poles))==0
    values=list(map(d3,pools))
    assert abs(values[0]-values[1])<1e-7
    assert abs(values[0]-values[2])<2e-6
    assert min(map(abs,values))>1e-3
    print("higher-propagator third differences:",*values,flush=True)
    exact=S.Rational(21,2)*S.log(5)-24*S.log(2)+S.I*(6*S.log(5)-27*S.log(2))
    for seq in bubbles:
        residue=d3(seq)-exact
        def prime_log(z):
            a,b=z.args[0].as_numer_denom()
            return sum(e*S.log(p) for p,e in S.factorint(int(a)).items())-sum(
                e*S.log(p) for p,e in S.factorint(int(b)).items())
        assert S.expand(residue.replace(lambda z:z.func==S.log,prime_log))==0,residue
    for k,v in enumerate(values):
        print("signed total ordinary source contrast",k,v+complex(exact),flush=True)
    print("exact bubble contrast",exact,flush=True)

if __name__=="__main__":
    run(*map(Path,sys.argv[1:3]))
