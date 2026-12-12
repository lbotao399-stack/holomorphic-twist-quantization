#!/usr/bin/env python3
"""Free Lie colour check of the projected Ward reconstruction, with exact fractions.

All coefficients are read after extracting 1/(16 pi^2) as in I, Sec. 6.
A word is rooted at external index A; B denotes the other external index.
The leaves F, V0,V1, L0,L1 are independent tilde f, V_+, bar lambda.
Suffix d means the derivative on that leaf along the chosen b. No rank
specialization. All summations precede the physical f = curl + g[V0,V1].
"""
from collections import Counter
from fractions import Fraction as R
from functools import lru_cache
from itertools import product

eps = [(0, 1, 1), (1, 0, -1)]
def clean(p):
    return Counter({w:c for w,c in p.items() if c})

def add(*parts):
    r = Counter()
    for a, p in parts:
        for w,c in p.items():
            r[w] += a*c
    return clean(r)

@lru_cache(None)
def rooted(vertices, edge):
    """C_{i j k} = kappa(i,[j,k]) in component notation, using C for the bracket."""
    for k, v in enumerate(vertices):
        if edge not in v:
            continue
        x = v.index(edge)
        t = vertices[:k]+vertices[k+1:]
        a = rooted(t, v[(x+1)%3])
        b = rooted(t, v[(x+2)%3])
        z = Counter()
        for i, s in a.items():
            for j, u in b.items():
                z[i+j] += s*u
                z[j+i] -= s*u
        return clean(z)
    return Counter({(edge,): 1})

def tree(vertices, fields):
    """fields (ordered as printed) includes odd leaves. Reorder their coefficients."""
    result = Counter()
    for w,c in rooted(tuple(vertices),'A').items():
        assert sorted(w) == sorted(list(fields)+['B'])
        indices = [w.index(i) for i in fields if fields[i][0]=='L']
        sign = (-1)**sum(x>y for k,x in enumerate(indices) for y in indices[k+1:])
        result[tuple(fields.get(i,i) for i in w)] += sign*c
    return clean(result)

def act(p, mode):
    """Left Koszul rule, with the divisor in the contracting homotopy."""
    out = Counter()
    for w,c in p.items():
        n = sum(t[0] in 'VL' for t in w)
        sign = 1
        for i,t in enumerate(w):
            if mode=='q' and t[0]=='V':
                out[w[:i]+('L'+t[1:],)+w[i+1:]] -= 2*sign*c
            if mode=='h' and t[0]=='L':
                out[w[:i]+('V'+t[1:],)+w[i+1:]] -= R(1,2*n)*sign*c
            if mode=='d' and t!='B':
                out[w[:i]+(t+'d',)+w[i+1:]] += c
            if t[0]=='L':
                sign *= -1
    return clean(out)

def q(p): return act(p,'q')
def h(p): return act(p,'h')
def d(p): return act(p,'d')

def mixed(order,b):
    """Terms in s1'(c^U f_X) (b=None) or s1'(c^U partial_b f_X).
    Each tuple gives coefficient, vertices with free U,X and ordered fields.
    """
    for a,r,s in eps:
        if order==2:
            v = ['UCi','XDi']
            if b is None:
                yield 4*s,v, dict(C=f'L{a}',D=f'L{r}')
            else:
                yield R(4*s,3),v,dict(C=f'L{a}d',D=f'L{r}')
                yield R(8*s,3),v,dict(C=f'L{a}',D=f'L{r}d')
                if a==b:
                    yield 4*s,v,dict(C=f'L{r}d',D=f'L{b}')
                else:
                    yield 4*s,v,dict(C=f'L{r}e',D=f'L{b}')
        elif b is not None:
            for chain,coef in [('CDE',2),('ECD',1),('CED',2)]:
                x,y,z=chain
                yield R(-s*coef,3), ['U'+x+'i',y+'ij','X'+z+'j'],dict(C=f'L{a}',D=f'L{r}',E=f'V{b}')
            yield R(-s,3), ['UCi','Eij','XDj'],dict(C=f'L{b}',D=f'L{a}',E=f'V{r}')

def ward(order,b,side):
    """-g times the two cross terms of the Ward identity. g stripped.
    side A means the derivative on A. side B means the derivative on B.
    """
    rows = []
    for y,x in ('AB','BA'):
        for coeff,v,fields in mixed(order,b):
            verts = ['W'+y+'U'] + [t.replace('X',x) for t in v]
            rows.append((coeff if side==y else -coeff, tree(verts,dict(fields,W='F'))))
        if y==side:
            for coeff,v,fields in mixed(order,None):
                verts = ['W'+y+'U'] + [t.replace('X',x) for t in v]
                rows.append((-coeff,d(tree(verts,dict(fields,W='F')))))
    return add(*rows)

def physical(p):
    """Split ftilde into curl and the quadratic term after applying h."""
    result = [Counter(),Counter()]
    for w,c in p.items():
        i=next(i for i,t in enumerate(w) if t[0]=='F')
        assert sum(t[0]=='F' for t in w)==1
        # Curl = partial_0 V_1 - partial_1 V_0; d is the free derivative.
        for j,k,s in eps:
            result[0][w[:i]+(f'V{k}'+('d' if j==free else 'e')+w[i][1:],)+w[i+1:]]+=s*c
            for u,v in ([('d',''),('','d')] if w[i]=='Fd' else [('','')]):
                result[1][w[:i]+(f'V{j}'+u,f'V{k}'+v)+w[i+1:]]+=s*c
    return list(map(clean,result))

def cov0():
    """Connection in I (s07:eq:ff), including its sign."""
    rows=[]
    for a,r,s in eps:
        for v in [('AXi','iBY'),('AYi','iBX')]:
            rows.append((2*s,tree(v+('XPW',),dict(P=f'V{a}',W='F',Y=f'L{r}'))))
    return add(*rows)

def verify():
    global free
    base = ward(2,None,None)
    assert q(cov0())==base and base
    assert add((1,h(base)),(1,q(h(cov0()))))==cov0()
    print('undifferentiated connection agrees with (s07:eq:ff)')
    for free in range(2):
        for j in (2,3):
            m = add(*[(c,tree([t.replace('U','A').replace('X','B') for t in v],fields))
                      for c,v,fields in mixed(j,free)])
            assert m and not q(m)
            left,right = [ward(j,free,s) for s in 'AB']
            assert add((1,left),(1,right)) == (d(base) if j==2 else {})
            for source in (left,right):
                assert source and not q(source)
                assert q(h(source)) == source and not h(h(source))
            assert add((1,h(left)),(1,h(right))) == (d(h(base)) if j==2 else {})
        for s in 'AB':
            c3,c4a = physical(h(ward(2,free,s)))
            c4b,c5 = physical(h(ward(3,free,s)))
            c4 = add((1,c4a),(1,c4b))
            print('dotted',free,'side',s,'g^3, g^4, g^5 nonzero words',len(c3),len(c4),len(c5))
            assert c3 and c4 and c5
            if free==0 and s=='A':
                print('g^5 sample',next(iter(sorted(c5.items())))[0],str(c5[sorted(c5)[0]]))
    print('PASS')
if __name__=='__main__':
    verify()
