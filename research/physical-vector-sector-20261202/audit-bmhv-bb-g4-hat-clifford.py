#!/usr/bin/env python3
"""Audit the scalar hatted Clifford reduction on the marked g^4 bb census."""
from collections import Counter
from functools import lru_cache
import itertools
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
import model as M
import bmhv as B

old=B.hat_value
seen=Counter()
patterns={}
statistics=Counter()

def get_blocks(n):
    """Restricted-growth strings enumerate each equality pattern once."""
    if n==0:
        yield ()
        return
    for prev in get_blocks(n-1):
        for j in range(max(prev,default=-1)+2):
            yield prev+(j,)

def clifford_scalar(word,assignment):
    mask=0
    sign=1
    for index in word:
        j=assignment[index]
        if (mask>>(j+1)).bit_count() & 1:
            sign=-sign
        if mask & (1<<j): # Gamma_j^2=-1
            sign=-sign
        mask ^= 1<<j
    return sign if not mask else 0

@lru_cache(None)
def falling_factorial(n):
    v=[1]
    for j in range(n):
        w=[0]*(len(v)+1)
        for i,a in enumerate(v):
            w[i]-=j*a
            w[i+1]+=a
        v=w
    return tuple(v)

def index_quotient(words,edges):
    nodes=dict.fromkeys(itertools.chain(itertools.chain.from_iterable(words),
                                      itertools.chain.from_iterable(edges)))
    parent={x:x for x in nodes}
    def root(x):
        while parent[x]!=x:
            x=parent[x]
        return x
    for x,y in edges:
        parent[root(y)]=root(x)
    groups={}
    for x in nodes:
        q=root(x)
        groups.setdefault(q,len(groups))
    return tuple(tuple(groups[root(x)] for x in w) for w in words),len(groups)

@lru_cache(None)
def independent(words,n):
    coeff=Counter()
    for part in get_blocks(n):
        c=1
        for w in words:
            c*=clifford_scalar(w,part)
            if not c:break
        if not c:continue
        for k,m in enumerate(falling_factorial(1+max(part,default=-1))):
            coeff[k]+=m*c
    return {k:m for k,m in coeff.items() if m}

def compare(words,flags,labels,pairs):
    cn,n=index_quotient(words,labels+pairs)
    seen[n]+=1
    actual=old(words,flags,labels,pairs)
    check=independent(cn,n)
    patterns[cn,n]=check
    if check!=actual:
        raise ValueError((cn,n,actual,check))
    return check
assert independent(((0,1,0,1),),2)=={1:2,2:-1}
assert independent(((0,1,1,0),),2)=={2:1}
assert independent(((0,1),),2)=={1:-1}
assert independent(((0,),),1)=={}

class AuditRing(B.Ring):
    """Run the literal Wick slot census; audit its hat branches before the UV integral."""
    def __init__(self):
        super().__init__(M.Model,B.Engine(4,0))
        self.last=None
    def evaluate(self,terms,legs,lines,assign,ext,results):
        # One exterior spinor, three exterior vectors. Relabeling the vectors
        # leaves the hat edge/word system untouched.
        key=(terms,legs,tuple(sorted(assign)))
        statistics["exterior_attachments"]+=1
        if key==self.last:return
        self.last=key
        if any((v,si) in assign for v,t in enumerate(terms) for si,l in t.hat_mom):
            statistics["zero_external_hat_derivative"]+=1
            return
        statistics["canonical_attachments"]+=1
        names={}
        def global_label(v,l):
            return names.setdefault((v,l),f"g{len(names)}")
        nodes=[]
        labels={}
        for v,t in enumerate(terms):
            for si,l in t.hat_mom:
                x=("Kh",v,si,l)
                nodes.append(x)
                labels[x]=global_label(v,l)
        oriented=[]
        merges=[]
        fermion_lines=[]
        for a,b in lines:
            a,b=sorted((a,b))
            line=len(oriented)
            oriented.append((a,b))
            sa,sb=terms[a[0]].slots[a[1]],terms[b[0]].slots[b[1]]
            if sa.f=="V" and sa.hat:
                merges.append((global_label(a[0],sa.label),global_label(b[0],sb.label)))
            if sa.f=="L":
                fermion_lines.append(line)
        for bits in itertools.product((False,True),repeat=len(fermion_lines)):
            marked={l for l,b in zip(fermion_lines,bits) if b}
            words=[(i,("K",) if i in marked else ()) for i in range(len(oriented))]
            last=self.hat(terms,oriented,words,assign,nodes,labels,merges,global_label)
            statistics["hat_branches"]+=1
            if last is None:
                statistics["zero_hat_branches"]+=1
            else:
                r,poly=last
                for j in poly:statistics[f"n_power_{j}_branches"]+=1

ordinary_source=M.product(M.f_part("A"),M.f_part("B"),"ff")
left=M.product(M.E_f("A"),M.f_part("B"),"left")
right=M.product(M.f_part("A"),M.E_f("B"),"right")
marked_source=B.Vertex("E_ff",left.terms+right.terms,0)
delta=M.delta0()
col=[("_x","a","b"),("_x","c","d")]
d=np.eye(4)
def V(hat,label):
    return [B.Slot("V",x,j in hat,label if j in hat else None)
            for j,x in enumerate("abcd")]
g4=-M.g**2/4
quartic=B.Vertex("4g",[
    B.Term(V((),None),g4*np.einsum("mr,ns->mnrs",d,d),colour=col,name="4g_bb"),
    B.Term(V((0,2),"m"),g4*d,colour=col,name="4g_hb"),
    B.Term(V((1,3),"n"),g4*d,colour=col,name="4g_bh")],2)
bulk=[M.gaugino_gluon(),M.three_gluon(),M.ghost_gluon(),quartic]
ext=[("L",0,"C"),("V",1,"D"),("V",2,"E"),("V",3,"G")]
def main():
    B.hat_value=compare
    result={}
    for use_delta,src in [(False,marked_source),(True,ordinary_source)]:
        statistics.clear()
        seen.clear()
        for r in range(5-use_delta):
            for v in itertools.product(bulk,repeat=r):
                if sum(x.order for x in v)+use_delta*delta.order>4:continue
                seqs=[v] if not use_delta else [v[:i]+(delta,)+v[i:] for i in range(r+1)]
                for seq in seqs:
                    AuditRing().run(src,seq,ext,order=4)
        result["bulk_defect" if use_delta else "marked_source"]={
            "statistics":dict(sorted(statistics.items())),
            "clifford_reductions_by_constraint_rank":dict(sorted(seen.items()))}
    result["distinct_equality_pattern_inputs"]=independent.cache_info().currsize
    result["equality_pattern_table"]=[
        {"words":word,"constraint_rank":rank,"scalar_polynomial":poly}
        for (word,rank),poly in sorted(patterns.items())]
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
