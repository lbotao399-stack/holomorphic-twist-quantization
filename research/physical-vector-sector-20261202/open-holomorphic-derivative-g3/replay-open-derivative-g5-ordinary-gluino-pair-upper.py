#!/usr/bin/env python3
"""Ordinary open-relative-source two-gluino hexagons and archived pentagon controls."""
from collections import Counter,defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from itertools import combinations,product
from pathlib import Path
from multiprocessing import Pool
import argparse,json
import numpy as np

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
P=load("replay-open-derivative-g4-ordinary-gluino-pair-pentagons")
X=load("replay-open-derivative-g5-ordinary-vector-hexagons")
V,Q,B=P.V,P.Q,P.B

def admissible(w):
    # Vector cycle at both source sockets, one open continuous Majorana chain.
    return w.count('f')>=2 and 'v' not in w.strip('v')

def words(order):
    return sorted(''.join(w) for w in product('fv',repeat=order) if w.count('f')>=2)

def check_degree():
    from sympy import Matrix
    mm,_,_=X.P.R.settings(5)
    assert all(any(sum(mm[i,d] for i in ids) for d in range(4))
               for n in range(1,6) for ids in combinations(range(5),n))
    assert tuple(Matrix(mm.tolist()).T.nullspace()[0])==(3,-9,-4,4,1)
    packet=[]
    for p in range(4):
        for f in range(2,6):
            for c in range(4):
                for q in range(2):
                    if p+f+c+2*q!=5:continue
                    n=1+f+c+q
                    rank=3-p+c+f-1
                    assert rank==2*n-5
                    packet.append([p,f,c,q,n,rank])
    return packet

def raw(order,slot,word,audit=False):
    if not admissible(word):return [slot,word,'barred',0,[]]
    if order==4:
        mm,pol,colors=V.R.settings(4)
    else:
        mm,pol,colors=X.P.R.settings(5)
    pol=list(pol)
    pol[slot]=Q.vertices(mm[slot],pol[slot])
    active=[0,slot,*[j for j in range(1,order) if j!=slot]]
    ext=[('L' if i<2 else 'V',j,'CDEFG'[j]) for i,j in enumerate(active)]
    ff=V.W.G.P.F.relative_sources(False)['partial']
    src=Q.T.select(B.Vertex(ff.name,[t for t in ff.terms if t.order==0 and len(t.slots)==2],0))
    seq=tuple(map(Q.T.select,({"f":V.W.M.gaugino_gluon(),"v":V.W.G.P.F.R.R.g3}[n] for n in word)))
    class Barred(P.Pair):
        def propagator(self,*args):
            return [x for x in super().propagator(*args) if not x[1]]
    class Enough(Exception):pass
    class Audited(Barred):
        checks=0
        components=0
        def evaluate(self,terms,legs,lines,assign,ext,res):
            if self.checks<2:
                color=self.colour(terms,lines,assign,ext)
                if color and V.R.col(color[1],colors):
                    # Contract the full external tensor after Wick expansion.
                    pp=defaultdict(lambda:defaultdict(dict))
                    qq=defaultdict(lambda:defaultdict(dict))
                    packed=self.projected(terms,assign)
                    marked=[("X" if f=="V" else f,j,c) for f,j,c in ext]
                    B.Ring.evaluate(self,packed,legs,lines,assign,marked,pp)
                    B.Ring.evaluate(self,terms,legs,lines,assign,ext,qq)
                    p,q=pp.get(color[1],{}),qq.get(color[1],{})
                    new=0
                    for k in p.keys()|q.keys():
                        a,b=p.get(k,{}),q.get(k,{})
                        for h in a.keys()|b.keys():
                            u=self.spin(a.get(h,0),ext,True)
                            v=self.spin(b.get(h,0),ext,False)
                            assert u==v,(slot,word,k,h,u,v)
                            new+=bool(u)
                    if new:
                        self.components+=new
                        self.checks+=1
                        if self.checks==2:raise Enough
            return super().evaluate(terms,legs,lines,assign,ext,res)
    p=(Audited if audit else Barred)(mm,pol,ext,colors,False)
    try:p.run(src,seq,ext,order=order)
    except Enough:assert audit
    rows=[[r,[[k,str(V.R.M.R.dyadic(z))] for k,z in sorted(m.items()) if z]]
          for r,m in sorted(p.rows.items()) if any(m.values())]
    if audit:return {'slot':slot,'word':word,'Wick_checks':p.checks,'nonzero_projected_coefficients':p.components}
    return [slot,word,'barred',p.sites,rows]

def work(r):return raw(*r)

def axis_control(j):
    for w in ('fffff','vffff','ffffv','vfffv','fffvv','ffvvv','vvvff'):
        r=raw(5,j,w,audit=True)
        if r['Wick_checks']==2:return r
    raise ValueError(j)

def key(r):return (r[0],r[1])

def main():
    p=argparse.ArgumentParser()
    p.add_argument('order',type=int,choices=(4,5))
    p.add_argument('dest',type=Path)
    p.add_argument('--journal',type=Path)
    p.add_argument('--workers',type=int,default=7)
    p.add_argument('--control',type=Path)
    p.add_argument('--axis-control',action='store_true')
    o=p.parse_args()
    degree=check_degree()
    todo=[(o.order,j,w) for j in range(1,o.order) for w in words(o.order)]
    if o.axis_control:
        assert o.order==5
        with Pool(o.workers) as ex:
            r=ex.map(axis_control,range(1,5))
        assert sum(x['Wick_checks'] for x in r)==8
        o.dest.write_text(json.dumps(r,indent=1)+'\n')
        print(r,flush=True)
        return
    if o.control:
        old=[r for r in json.loads(o.control.read_text()) if r[2]=='barred']
        assert o.order==4 and set(map(key,old))=={(j,w) for _,j,w in todo}
        with Pool(o.workers) as ex:
            rr=ex.map(work,[(4,j,w) for j,w,_,_,_ in old])
        for n,r in zip(rr,old):
            assert key(n)==key(r) and json.loads(json.dumps(n[4]))==r[4],(n[:4],r[:4])
            if not admissible(r[1]):assert not r[3] and not r[4]
        out={"g4_barred_checked_jobs":len(old),"g4_exact_checked_routes":sum(len(r[4]) for r in old),"g4_species_exclusions":sum(not admissible(r[1]) for r in old),"g5_rank_census":degree}
        o.dest.write_text(json.dumps(out,indent=2)+"\n")
        print(out,flush=True)
        return
    assert o.journal
    sig=sha256(repr(todo).encode()).hexdigest()
    d={}
    if o.journal.exists():
        for L in o.journal.read_text().splitlines():
            s,r=json.loads(L)
            assert s==sig and key(r) not in d
            d[key(r)]=r
    rem=[t for t in todo if (t[1],t[2]) not in d]
    print("jobs",len(todo),"done",len(d),"species-compatible",sum(admissible(w) for _,_,w in todo),flush=True)
    with Pool(o.workers) as ex,o.journal.open('a',buffering=1) as out:
        for r in ex.imap_unordered(work,rem,chunksize=1):
            out.write(json.dumps([sig,r],separators=(',',':'))+'\n')
            d[key(r)]=r
            if r[4]:print(len(d),*r[:4],len(r[4]),flush=True)
    assert len(d)==len(todo)
    o.dest.write_text(json.dumps([d[k] for k in sorted(d)],separators=(',',':'))+'\n')

if __name__=='__main__':main()
