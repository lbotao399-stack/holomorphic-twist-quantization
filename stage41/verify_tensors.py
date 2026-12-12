"""Construct the ordered tensors from the three cubic monomials, then test cut signs."""
from collections import defaultdict
from functools import cache
from itertools import permutations,product,combinations
from pathlib import Path
import json
import sympy as sp

odd = dict(c=1, f=0, phib=0, psi=1)
dual = dict(c="f", f="c", phib="psi", psi="phib")
M = dict(c=-1, f=1, phib=-1, psi=1)  # lifted superfield pairing, first slot
scale = dict(c=1, f=-4, phib=1, psi=sp.I*sp.sqrt(2))
g=sp.Symbol("g")
H=[(g/2,"C",("f","c","c")), (sp.I*g,"t",("c","phib","psi")),
   (sp.Rational(1,6),"W",("phib","phib","phib"))]


def koszul(p,parity):
    return (-1)**sum(parity[i]*parity[j] for i,j in combinations(p,2) if i>j)


def canon(factors):
    sign=1
    ans=[]
    for name,ijk in factors:
        i,j,k=ijk
        if name=="C" and j>k:
            j,k=k,j
            sign*=-1
        if name=="W":
            i,j,k=sorted(ijk)
        ans.append((name,(i,j,k)))
    return sign,tuple(sorted(ans))


@cache
def vertices(x):
    ans=defaultdict(lambda:0)
    for coeff,name,slots in H:
        for p in permutations(range(3)):
            y,v,u=[slots[i] for i in p]
            if dual[x]!=y:
                continue
            ids=tuple("xvu"[p.index(j)] for j in range(3))
            sign,f=canon([(name,ids)])
            polarity=koszul(p,[odd[j] for j in slots])
            ans[v,u,f[0]] += sign*polarity*coeff*(-1)**odd[x]*M[x]
    return [(v,u,f,sp.expand(t)) for (v,u,f),t in ans.items() if t]


def contracted(word):
    patterns=[]
    for vs in product(*(vertices(x) for x in word)):
        if not all(dual[a[1]]==b[0] for a,b in zip(vs,vs[1:])):
            continue
        v0,un=vs[0][0],vs[-1][1]
        coeff=sp.Integer(1)
        fac=[]
        for j,(x,(v,u,(typ,idx),h)) in enumerate(zip(word,vs)):
            names=dict(x=("ABC" if x in "cf" else "IJK")[j],
                       v=("D" if v in "cf" else "L") if j==0 else str(j),
                       u=("E" if u in "cf" else "M") if j==len(word)-1 else str(j+1))
            fac.append((typ,tuple(names[k] for k in idx)))
            coeff*=scale[x]*h
            if j!=len(word)-1:
                coeff*=M[u]
        patterns.append((v0+" "+un,sp.simplify(coeff/(scale[v0]*scale[un])),fac))
    return patterns


def canonical_terms(terms):
    ans=defaultdict(lambda:0)
    for ends,c,fac in terms:
        dummies=sorted(set(i for _,idx in fac for i in idx if i.isdigit() or i in "FGNP"))
        readings=[]
        for p in permutations("12"[:len(dummies)]):
            names=dict(zip(dummies,p))
            s,f=canon([(k,tuple(names.get(i,i) for i in idx)) for k,idx in fac])
            readings.append((f,s))
        f,s=min(readings)
        ans[ends,f]+=s*sp.sympify(c)
    return {k:sp.expand(v) for k,v in ans.items() if sp.expand(v)!=0}


def archive(table):
    assert table["convention"]=="C135"
    for n in (1,2):
        count=networks=0
        for w in product(odd,repeat=n+1):
            existing=table["B_"+str(n)][" ".join(w)]
            target=canonical_terms([(k,c,f) for k,terms in existing.items() for c,f in terms])
            trial=canonical_terms(contracted(w))
            assert trial==target,(w,trial,target)
            networks+=len(trial)
            count+=bool(trial)
        print(f"n={n}  species words={4**(n+1)}  nonzero={count}  exact archived networks={networks}")


def parity_check(n):
    # Initial order: X0...Xn, then Y0 L0 R0 ... Yn Ln Rn. Yi is dual to Xi.
    # For each pair ordering extract the slot permutation sign without
    # folding any derivative signs into the vertices. Use the same orientation
    # of every ordinary line and the cut, and keep the final two outputs in order.
    N=n+1
    order=[(j,N+3*j) for j in range(N)]
    for j in range(n,0,-1):
        order.insert(j+1,(N+3*(j-1)+2,N+3*j+1))
    assert len(order)==2*n+1
    ends=[N+1,N+3*n+2]
    trials=0
    for x in product((0,1),repeat=N):
        for first in (0,1):
            par=list(x)
            l=first
            swaps=0
            for a in x:
                r=1^a^l
                par.extend([1-a,l,r])
                swaps+=l*r
                l=1-r
            assert (swaps+first*r+sum(i*j for i,j in combinations(x,2)))%2==0
            for c in range(len(order)):
                perm=list(order[c])
                for j,p in enumerate(order):
                    if j!=c:
                        perm.extend(p)
                perm.extend(ends)
                # Each pair has odd total parity. Extracting the cut first
                # should give exactly the Leibniz sign relative to the first cut.
                # Moving U through its following spoke cancels the sign
                # (-1)^|U| of the chain pairing in the superfield kernel.
                rail_sign=(-1)**sum(par[N+3*j+2] for j in range(n))
                assert rail_sign*koszul(perm,par)==(-1)**c,(n,x,first,c)
                trials+=1
    print(f"n={n}  direct graded cut permutations={trials}, chain reversal OK")


if __name__=="__main__":
    f=Path(__file__).resolve().parents[1]/"stage31/q2general/q2_table_C135.json"
    archive(json.loads(f.read_text()))
    for n in range(1,6):
        parity_check(n)
