"""Evaluate open cubic trees from physical vertices, before the Schwinger shift."""
from functools import lru_cache
from itertools import permutations,product
from math import prod
from random import Random
from sympy import Rational, expand, Matrix, I, eye, zeros, symbols
from vertices import (L, cut, uncut, fermion, prop, conversion, insert, pair, det,
                      dot, curve, mix, external, tensor, three_fast, parameters)


def trees(indices):
    if len(indices)==1:
        yield indices[0]
    for k in range(1,len(indices)):
        yield from product(trees(indices[:k]),trees(indices[k:]))


def forest(indices):
    if not indices:
        yield ()
    for k in range(1,len(indices)+1):
        for x in trees(indices[:k]):
            for z in forest(indices[k:]):
                yield (x,)+z


def leaves(tree):
    if isinstance(tree,int):
        return (tree,)
    return leaves(tree[0])+leaves(tree[1])


class Wick:
    def __init__(self,b,c,qs):
        self.b,self.c,self.qs = b,c,qs
        self.momentum = lru_cache(None)(self._momentum)
        self.branch = lru_cache(None)(self._branch)
        self.reduced = lru_cache(None)(self._reduced)

    def _momentum(self, tree):
        if isinstance(tree,int):
            return self.qs[tree]
        return self.momentum(tree[0])+self.momentum(tree[1])

    def _reduced(self,tree):
        if isinstance(tree,int):
            return 1
        l,r = tree
        return self.reduced(l)*self.reduced(r)*I*det(self.momentum(l),self.momentum(r))

    def _branch(self, tree, pos):
        if isinstance(tree,int):
            return (cut if tree == pos else uncut)(self.qs[tree])
        l,r = tree
        x,y = self.momentum(l),self.momentum(r)
        if pos in leaves(l):
            return self.branch(l,pos)*fermion(self.branch(r,None))*prop(x+y)
        if pos in leaves(r):
            return -self.branch(r,pos)*fermion(self.branch(l,None))*prop(x+y)
        return three_fast(-x,y,self.branch(l,None),self.branch(r,None))

    def path(self, forest, pos, conversion_to_ghost):
        """One root mark and one prescribed ghost history.

        None: vector channel or two-vector terminal dual vertex.
        -1: external ghost. j >= 0: mixed line on rail j+1.
        """
        prefix = I*L(self.b)/2
        ghost = int(conversion_to_ghost == -1)
        vector = None
        r = self.b
        for i,t in enumerate(forest):
            q = self.momentum(t)
            marked = pos in leaves(t)
            branch = self.branch(t,pos if marked else None)
            if marked:
                if conversion_to_ghost is not None:
                    assert i==len(forest)-1
                    # c from the left, E ending on the lambda_- slot.
                    return ghost*(branch*tensor(eye(4)[1,:],external).T)[0]
                vector = conversion(prefix,branch)
                prefix = None
            elif vector is not None:
                if i==len(forest)-1:
                    dual = (vector.T*curve*branch)[0]
                vector = three_fast(r,q,vector,branch)
            elif ghost:
                ghost *= insert(branch,r,q)
            else:
                z = prefix*fermion(branch)
                if conversion_to_ghost == i:
                    ghost = -(z*mix.T)[0]
                prefix = z*prop(q-r)
            r -= q
        assert r == -self.c
        return vector,(0 if marked else dual)

    def amplitudes(self,forest):
        v,aux = zeros(6,1),0
        ghost = []
        for t in forest:
            for pos in leaves(t):
                current,dual = self.path(forest,pos,None)
                v += current
                aux += dual
                if t==forest[-1]:
                    for change in range(-1,len(forest)-1):
                        while len(ghost)<=change+1:
                            ghost.append(0)
                        ghost[change+1] += self.path(forest,pos,change)
        return v,aux,ghost

    def check(self,forest,symbolic=False):
        v,aux,ghost = self.amplitudes(forest)
        n = len(forest)-1
        rails = [self.b]
        for t in forest:
            rails.append(rails[-1]-self.momentum(t))
        factor = prod(self.reduced(t) for t in forest)
        value = factor*kernel(rails)
        # The last vector is -value times the outgoing plus pair in V_-.
        # Tests both transverse and longitudinal rows, even when the
        # endpoint momenta coincide.
        expected = Matrix([0,0,-value*self.c[0],-value*self.c[1],0,0])
        assert not any(expand(x) for x in v-expected)
        assert not expand(dot(v,self.c))
        assert not expand(sum(ghost)+aux-value)
        if n:
            assert not expand(ghost[0]-ghost[1])
        for j in range(2,n+1):
            assert not expand(ghost[j]-2*ghost[j-1])
        if symbolic:
            return expand(value)
        return value


def kernel(rails):
    """Tridiagonal answer evaluated as a polynomial, including zero minors."""
    n = len(rails)-2
    d = [det(y,x) for x,y in zip(rails,rails[1:])]
    def omit(i,j):
        return prod(x for k,x in enumerate(d) if k not in (i,j))
    value = -sum(det(rails[i+1],rails[i-1])*pair(rails[i],rails[i])*omit(i-1,i)
                 for i in range(1,n+1))
    value += 2*sum(pair(rails[i],rails[i+1])*omit(i,i) for i in range(1,n))
    return (-I)**n*value


b = Matrix([1,0,0,0,0,0])
c = Matrix([0,1,0,0,0,0])


def check_symbolic():
    for n in (1,2,3):
        qs = [parameters(t) for t in ('p','q','r')[:n]]
        qs.append(b+c-sum(qs,zeros(6,1)))
        w = Wick(b,c,qs)
        value = w.check(tuple(range(n+1)),True)
        if n==2:
            x,y = qs[0][:2,0]
            z,r = qs[1][:2,0]
            a = 1-x-z
            # The forward planar trace projects this length-three chain with -1.
            assert not expand(value-(r*a*pair(qs[0],qs[0])+y*a*pair(qs[1],qs[1])
                                      +y*z*pair(qs[2],qs[2])))
        print(n,'loop fan before the shift, arbitrary two hats and both minus components,',
              len(value.as_ordered_terms()),'terms, vector longitudinal dual verified',flush=True)


def check_trees():
    rng = Random(62001)
    for n in range(1,7):
        qs = [Matrix([rng.randrange(-11,12) for _ in range(6)]) for _ in range(n)]
        qs.append(b+c-sum(qs,zeros(6,1)))
        w = Wick(b,c,qs)
        counts = [0,0,0]
        orders = permutations(range(n+1)) if n<=3 else (tuple(range(n+1)),)
        for order in orders:
            for f in forest(order):
                if len(f)<2:
                    continue
                value = w.check(f)
                counts[0] += 1
                counts[1] += int(value != 0)
                counts[2] += (n+1)+len(leaves(f[-1]))*len(f)
        print(n,'loops, trees/nonzero/marked histories',*counts,flush=True)


def canonical(tree):
    if isinstance(tree,int):
        return True
    l,r = tree
    return min(leaves(l)) < min(leaves(r)) and canonical(l) and canonical(r)


def check_distinct():
    from math import factorial
    rng = Random(62113)
    for n in range(1,5):
        p = 3*b-2*c
        q = 5*b+4*c
        qs = [Matrix([rng.randint(-7,7) for _ in range(6)]) for _ in range(n)]
        qs.append(p+q-sum(qs,zeros(6,1)))
        w = Wick(p,q,qs)
        count=paths=bridges=0
        for order in permutations(range(n+1)):
            for f in forest(order):
                if not all(map(canonical,f)):
                    continue
                count += 1
                bridges += len(f)==1
                paths += len(f)==n+1
                value = w.check(f)
                if len(f)==1:
                    assert not value
        assert count == prod(range(1,2*n+2,2))
        assert paths == factorial(n+1)
        assert bridges == prod(range(1,2*n,2))
        print(n,'loops, distinct cubic trees / bridges / fans',count,bridges,paths,flush=True)
    # A zero minor at each possible position. Division by such a minor
    # would be invalid in a proper subtraction.
    for n in range(1,7):
        for j in range(n+1):
            rails=[b]+[Matrix([rng.randint(-7,7) for _ in range(6)]) for _ in range(n)]+[-c]
            if j==n:
                rails[j][0]=0
            else:
                rails[j+1][0:2,0]=2*rails[j][0:2,0]
            assert det(rails[j],rails[j+1])==0
            w=Wick(b,c,[x-y for x,y in zip(rails,rails[1:])])
            w.check(tuple(range(n+1)))
    print('zero minor controls',sum(range(2,8)))


if __name__=='__main__':
    check_symbolic()
    check_trees()
    check_distinct()
