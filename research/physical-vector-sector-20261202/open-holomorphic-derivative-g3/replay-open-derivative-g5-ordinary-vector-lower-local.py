#!/usr/bin/env python3
"""Factor the pure-vector Wick cycle into local color/Lorentz slot tensors."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import combinations, permutations, product
from math import prod,factorial
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
D=SourceFileLoader("lower",str(H/"replay-open-derivative-g5-ordinary-vector-lower.py")).load_module()
X=D.X
O=D.V.load("ordered-bb-vector-cycle")
DCT=D.V.W.G.P.F
Z=(0,)*5
E=tuple(tuple(int(i==j) for i in range(5)) for j in range(5))

def groupings(active,sizes):
    if not sizes:
        assert not active
        yield ()
    else:
        for q in combinations(active,sizes[0]):
            left=tuple(j for j in active if j not in q)
            for rest in groupings(left,sizes[1:]):
                yield (q,*rest)

def poly_chain(left,right):
    dst={}
    for k,x in left.items():
        for j,y in right.items():
            w=x@y
            if not np.any(w):
                continue
            key=tuple(i+l for i,l in zip(k,j))
            if key in dst: dst[key]+=w
            else:dst[key]=w
    return {k:v for k,v in dst.items() if np.any(v)}

class Payload:
    def __init__(self,order):
        self.order=order
        self.mom,self.pol,self.cols=X.settings(5) if order==5 else D.V.settings(order)
        self.ct=tuple(self.cols)
        self.c=tuple(DCT.R.R.g3.terms); self.q=tuple(DCT.R.R.g4.terms)
        self.sources=DCT.relative_sources(False)

    @lru_cache(None)
    def colour(self,t,a,b,other,es):
        result=np.zeros((3,3),dtype=int)
        fixed={"A":self.ct[0],"B":self.ct[1]}
        fixed.update({t.slots[j].col:self.ct[i+2] for j,i in zip(other,es)})
        loc={s.col for s in t.slots}
        fixedkeys=set(fixed)|loc
        dummy=tuple(sorted({v for c in t.colour for v in (c[1:] if c[0]=="d" else c)}
                           -fixedkeys))
        for i,j in product(range(1,4),repeat=2):
            col=fixed|{t.slots[a].col:i,t.slots[b].col:j}
            z=0
            for cs in product(range(1,4),repeat=len(dummy)):
                here=col|dict(zip(dummy,cs))
                z+=prod((int(here[c[1]]==here[c[2]]) if c[0]=="d"
                         else O.C.structure(*(here[x] for x in c))) for c in t.colour)
            result[i-1,j-1]=z
        return result

    @lru_cache(None)
    def packed(self,t,a,b,other,es):
        bar=[i for i,s in enumerate(t.slots) if not s.hat]
        tens=t.tensor
        ext=dict(zip(other,es))
        for i in reversed(range(len(bar))):
            if bar[i] in ext:
                tens=np.tensordot(tens,self.pol[ext[bar[i]]],axes=(i,0))
        bar=[i for i in bar if i not in other]
        if len(bar)==2 and bar!=[a,b]:
            tens=np.swapaxes(tens,0,1)
        return tens

    @lru_cache(None)
    def local(self,ts,es,pin,pout,source):
        out=defaultdict(lambda:np.zeros((15,15),complex))
        for t in ts:
            assert not any(t.bilinears)
            for a,b in permutations(range(len(t.slots)),2):
                other=tuple(j for j in range(len(t.slots)) if j not in (a,b))
                if not all(t.slots[j].f=="V" and not t.slots[j].hat for j in other) or any(j in other for j,_ in t.hat_mom):
                    continue
                for e in permutations(es):
                    color=self.colour(t,a,b,other,e)
                    if not np.any(color):
                        continue
                    packed=self.packed(t,a,b,other,e)
                    momt={j:(0,self.mom[k]) for j,k in zip(other,e)}
                    sign=-1 if source else 1
                    momt[a]=sign,sign*np.asarray(pin)
                    momt[b]=-sign,-sign*np.asarray(pout)
                    # The source ends are barred. Internal hatted pieces
                    # only join through the unique common hatted loop vector.
                    phat=[momt[i][0] for i,_ in t.hat_mom]
                    assert all(phat)
                    choices=[]
                    for j in t.mom_slots:
                        s,p=momt[j]
                        vec=np.eye(4)
                        choices.append([(Z,p)]+[(E[i],s*vec[i]) for i in range(4) if s])
                    for terms in product(*choices):
                        k=tuple(sum(t[0][i] for t in terms)+(len(phat) if i==4 else 0) for i in range(5))
                        val=packed
                        for table in reversed(terms):
                            val=np.tensordot(val,table[1],axes=(-1,0))
                        if not np.any(val):
                            continue
                        ra=4 if t.slots[a].hat else slice(0,4)
                        rb=4 if t.slots[b].hat else slice(0,4)
                        v=np.zeros((5,5),complex)
                        v[ra,rb]=val*prod(phat)
                        out[k]+=np.kron(color,v)
        return {k:x.T if source else x for k,x in out.items() if np.any(x)}

    def word(self, kind,s,word):
        ts=tuple(t for t in self.sources[kind].terms if t.order==s and len(t.slots)==s+2)
        if not ts:
            return {}
        out=defaultdict(lambda:defaultdict(complex))
        for source,*groups in groupings(tuple(range(self.order)),(s,*(1 if c=="c" else 2 for c in word))):
            route=[tuple(0 for _ in range(4))]
            for externals in groups:
                route.append(tuple(map(int,self.mom[list(externals)].sum(axis=0)+route[-1])))
            assert len(set(route))==len(route)
            poly=self.local(ts,source,route[0],route[-1],True)
            for j,(ch,es) in enumerate(zip(word,groups)):
                poly=poly_chain(poly,self.local(self.c if ch=="c" else self.q,es,route[j],route[j+1],False))
                if not poly:
                    break
            for k,v in poly.items():
                out[tuple(route)][k]+=np.trace(v)/2
        return {q:[(k,D.V.R.M.R.dyadic(z)) for k,z in sorted(v.items()) if z]
                for q,v in sorted(out.items()) if any(v.values())}

@lru_cache(maxsize=32768)
def from_text(z):
    return S.sympify(z)

def decode(raw):
    return {tuple(map(tuple,rt)):{(tuple(e),h,k):from_text(z) for e,h,k,z in r} for rt,r in raw}

def raw_payload(raw):
    assert all(k[-1]%2==0 for row in raw.values() for k,_ in row)
    return [[rt,[[k[:-1],k[-1],int(bool(k[-1])),
                     str(z*(2**(k[-1]//2-1)*factorial(k[-1]//2-1) if k[-1] else 1))]
                    for k,z in row]] for rt,row in sorted(raw.items())]

def expected_local(raw):
    b={rt:[(k[:-1],z) for k,z in r if not k[-1]] for rt,r in raw.items()}
    p=X.combine_local(b,False)
    h=X.combine_local(raw,True)
    return {r:[p[r],h[r]] for r in p if p[r] or h[r]}

def observed_local(raw):
    from run_ff_derivative import ANGULAR_SCALE
    vals=defaultdict(lambda:[S.S.Zero,S.S.Zero])
    for r,row in decode(raw).items():
        for (k,h,o),z in row.items():
            assert sum(k)<=1 and h==0 and o in (0,1)
            vals[r][o]+=z*(-2 if o else 1)/ANGULAR_SCALE
    return {r:v for r,v in vals.items() if any(v)}

def run(a):
    data=json.loads(a.from_raw.read_text()) if a.from_raw else [json.loads(l)[1] for l in a.from_journal.read_text().splitlines()]
    known={(n,k,g,w,m):(c,rows) for n,k,g,w,m,c,rows in data}
    assert all(n==a.order for n,*_ in known)
    words={j[1:4] for j in D.jobs(a.order,False)}
    if a.sector:
        words &= {tuple((k,int(g),w)) for k,g,w in (s.split(":") for s in a.sector)}
    if not a.complete:
        words &= {j[1:4] for j in known}
    sig=hashlib.sha256(repr((a.order,sorted(words))).encode()).hexdigest()
    rec={}
    if a.journal.exists():
        for l in a.journal.read_text().splitlines():
            sig0,j,raw,p,h,nchecks=json.loads(l)
            assert sig==sig0
            rec[tuple(j)]=(raw,p,h,nchecks)
    P=Payload(a.order)
    for k,g,w in sorted(words):
        # Raw tensor comparison is against the full ungrouped Wick runner.
        if (k,g,w) in rec:
            continue
        calc=P.word(k,g,w)
        raw=raw_payload(calc)
        loc=expected_local(calc)
        nchecks={}
        if x:=known.get((a.order,k,g,w,"raw")):
            got,obs=decode(raw),decode(x[1])
            assert got==obs,(k,g,w,len(got),len(obs),
                            (list((got.keys()^obs.keys())) or [r for r in got if got[r]!=obs[r]])[:1])
            nchecks["raw"]=len(got)
        if x:=known.get((a.order,k,g,w,"uv")):
            uv=observed_local(x[1])
            assert loc==uv,(k,g,w,loc,uv)
            nchecks["uv"]=len(loc)
        p,h=[str(S.expand(sum(v[i] for v in loc.values()))) for i in (0,1)]
        row=(raw,p,h,nchecks)
        with a.journal.open("a") as log:log.write(json.dumps([sig,[k,g,w],*row],separators=(",",":"))+"\n")
        rec[k,g,w]=row
        print(k,g,w,len(raw),p,h,nchecks,flush=True)
    a.dest.write_text(json.dumps([[a.order,k,g,w,*rec[k,g,w]] for k,g,w in sorted(rec)],separators=(",",":"))+"\n")

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("order",type=int,choices=(4,5))
    parser.add_argument("dest",type=Path)
    parser.add_argument("--journal",type=Path,required=True)
    aux=parser.add_mutually_exclusive_group(required=True)
    aux.add_argument("--from-raw",type=Path)
    aux.add_argument("--from-journal",type=Path)
    parser.add_argument("--sector",action="append")
    parser.add_argument("--complete",action="store_true")
    run(parser.parse_args())
if __name__=="__main__":main()
