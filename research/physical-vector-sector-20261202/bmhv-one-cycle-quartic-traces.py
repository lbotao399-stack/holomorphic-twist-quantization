"""Reduce connected one-loop four-color tensors by their graph, not by fitting SU(2)."""
from collections import Counter, defaultdict
from itertools import product

EX="CDEG"
WORDS=("CDEG","CDGE","CEDG")


def canonical(word):
    w="".join(word)
    assert len(w)==4 and sorted(w)==sorted(EX)
    flipped=w[::-1]  # Four skew-adjoint matrices give sign + under transposition.
    return min(t[i:]+t[:i] for t in (w,flipped) for i in range(4))


def sign(a,b):
    assert sorted(a)==sorted(b) and len(a)==len(set(a))
    ij=[a.index(x) for x in b]
    return (-1)**sum(ij[i]>ij[j] for i in range(len(ij)) for j in range(i+1,len(ij)))


def coeffs(key):
    fs,ds=key
    # A delta can be contracted to a line, keeping the exterior label
    # when the connected chain has an exterior end.
    root={}
    def find(a):
        while a in root:a=root[a]
        return a
    for a,b in ds:
        a,b=find(a),find(b)
        assert a!=b and not (a in EX and b in EX)
        if b in EX:a,b=b,a
        root[b]=a
    fs=tuple(tuple(find(a) for a in f) for f in fs)
    assert len(fs)==4 and all(len(set(f))==3 for f in fs)
    incidence=defaultdict(list)
    for i,f in enumerate(fs):
        for a in f:incidence[a].append(i)
    assert all(len(ns)==(1 if a in EX else 2) for a,ns in incidence.items())
    assert all(a in incidence for a in EX)

    core=set(range(len(fs)))
    def along(a,i):
        j,k=incidence[a]
        assert i in (j,k)
        return k if j==i else j
    def edges(i):
        return [a for a in fs[i] if a not in EX and along(a,i) in core]
    while leaf:=[i for i in core if len(edges(i))<2]:
        core.difference_update(leaf)
    assert len(core)>=2 and all(len(edges(i))==2 for i in core)

    def branch(a,i):
        if a in EX:return {(a,):1}
        j=along(a,i)
        assert j not in core
        b,c=sorted(set(fs[j])-{a})
        b0,c0=branch(b,j),branch(c,j)
        w=sign(fs[j],(a,b,c))
        out=Counter()
        for m,n in product(b0,c0):
            z=w*b0[m]*c0[n]
            out[m+n]+=z
            out[n+m]-=z
        return out

    factors=[]
    phase=1
    i=first=min(core)
    left=first_edge=min(edges(i))
    while True:
        right,=set(edges(i))-{left}
        a,=set(fs[i])-{left,right}
        phase*=sign(fs[i],(a,right,left))
        factors.append(branch(a,i))
        i,left=along(right,i),right
        if i==first:
            assert left==first_edge
            break
        assert len(factors)<len(core)
    assert len(factors)==len(core)
    out=Counter()
    for t in product(*factors):
        gain=phase
        for f,w in zip(factors,t):gain*=f[w]
        out[canonical(sum(t,()))]+=gain
    assert not set(out)-set(WORDS),(key,out)
    return len(core),tuple(out[w] for w in WORDS)
