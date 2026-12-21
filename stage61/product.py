"""Ordered one-loop marked product of two bottom words, with exact jets.

Use the Stage 42 tuple and weight conventions. The common 1/(32 pi**2)
is external, as in Charge.act(1, word). No cohomology representatives
or ranks are needed.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'stage42'/'eft'))
from charge import M, ODD, Charge, add, permutation_sign, tidy


def parity(w):
    return sum(x[0] in ODD for x in w) % 2


def times(left, right):
    total = defaultdict(int)
    for a, v in left.items():
        for b, w in right.items():
            add(total, a+b, v*w)
    return tidy(total)


def plus(*rows):
    total = defaultdict(int)
    for s, p in rows:
        for x, v in p.items():
            total[x] += s*v
    return tidy(total)


def derivative(terms, x, side):
    """Remove one occurrence of x, moving it to the indicated end first."""
    assert side in ('left','right')
    ans = defaultdict(int)
    for w, v in terms.items():
        for i, letter in enumerate(w):
            if letter == x:
                crossed = w[:i] if side == 'left' else w[i+1:]
                sign = -1 if x[0] in ODD and parity(crossed) else 1
                ans[w[:i]+w[i+1:]] += sign*v
    return tidy(ans)


def inc(w, i, s):
    x = list(w[i])
    x[2+s] += 1
    return w[:i]+(tuple(x),)+w[i+1:]


@lru_cache(maxsize=8192)
def distribute(w, powers):
    """Apply total translation derivatives to w in the two plus directions."""
    out = {w:1}
    for s, d in enumerate(powers):
        for _ in range(d):
            nxt = defaultdict(int)
            for a, v in out.items():
                for i in range(len(a)):
                    add(nxt, inc(a, i, s), v)
            out = tidy(nxt)
    return out


@lru_cache(maxsize=2048)
def triangle(first, second, shift=True):
    """Integrated determinant times (r P - t R)^first ((1-r)P + t R)^second."""
    out = defaultdict(F)
    for p in range(first[0]+1):
        for q in range(first[1]+1):
            for u in range(second[0]+1):
                for v in range(second[1]+1):
                    a, b = p+q, u+v
                    c = sum(first)+sum(second)-a-b
                    if c and not shift:
                        continue
                    weight = F(factorial(a)*factorial(b+c+1),
                               (c+1)*factorial(a+b+c+2))
                    weight *= (-1)**(sum(first)-a)
                    weight *= comb(first[0],p)*comb(first[1],q)
                    weight *= comb(second[0],u)*comb(second[1],v)
                    h, k = p+u, q+v
                    j, l = first[0]+second[0]-h, first[1]+second[1]-k
                    out[(h+1,k),(j,l+1)] += weight
                    out[(h,k+1),(j+1,l)] -= weight
    return tidy(out)


class Product:
    def __init__(self, charge, shift=True):
        self.q = charge
        self.shift = shift
        self.vertex = lru_cache(maxsize=512)(self._vertex)
        self.mark = lru_cache(maxsize=1024)(self._mark)

    def _vertex(self, x, y):
        kind, m = M[x[0]]
        term = derivative(self.q.act(0,(y,)),(kind,x[1],0,0),'left')
        return {w:-m*v for w,v in term.items()}

    def _mark(self, a, b):
        ans = defaultdict(int)
        if len(a) < 2:
            return {}
        for i, x in enumerate(a):
            r = a[:i]+a[i+1:]
            for j, y in enumerate(b):
                s = b[:j]+b[j+1:]
                # Pull the chosen entries to the front even if a,b are not sorted.
                idx = (i,len(a)+j)+tuple(k for k in range(len(a)+len(b))
                                         if k not in (i,len(a)+j))
                sign = permutation_sign(a+b,idx)
                for w, v in self.vertex(x[:2]+(0,0),y[:2]+(0,0)).items():
                    for (d, e), z in triangle(x[2:],y[2:],self.shift).items():
                        for wr, vr in distribute(w,d).items():
                            for rr, sr in distribute(r,e).items():
                                add(ans, wr+rr+s, sign*v*z*vr*sr)
        return tidy(ans)

    def linear(self, left, right):
        out = defaultdict(int)
        for a,v in left.items():
            for b,w in right.items():
                for word,c in self.mark(a,b).items():
                    out[word] += v*w*c
        return tidy(out)

    def ward(self, a, b):
        """Return four terms: Phi_2, Q0 m1, -m1(Q0 A,B), -(-1)^A m1(A,Q0 B)."""
        qa, qb = self.q.act(0,a), self.q.act(0,b)
        s = (-1)**parity(a)
        cross = plus((1,self.q.act(1,a+b)),
                     (-1,times(self.q.act(1,a),{b:1})),
                     (-s,times({a:1},self.q.act(1,b))))
        terms = ((1,cross), (1,self.q.linear(0,self.mark(a,b))),
                 (-1,self.linear(qa,{b:1})),(-s,self.linear({a:1},qb)))
        return terms, plus(*terms)
