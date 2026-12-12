"""Exact SU(2) and U(1) composition tests, including arbitrary derivative assignments.

Strip (32 pi^2)^(-n) and the common coupling monomial for each output. Exterior ordering is applied only
after each ordered term is computed. No Q_n is defined by a commutator.
"""
from collections import defaultdict
from functools import cache
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial as fac


@cache
def moment(pq):
    """Integrate a monomial on the ordered simplex product using beta CDFs."""
    n = len(pq)-1
    cumulative = {0: F(1)}
    weight = F(1, fac(n+sum(p for p, q in pq))*fac(n+sum(q for p, q in pq)))
    for p, q in reversed(pq):
        integral = defaultdict(F)
        for r, coef in cumulative.items():
            for j in range(q+1):
                power = r+p+j+1
                integral[power] += coef*F((-1)**j*comb(q, j)*fac(p+q+1), power)
        cumulative = integral
    return weight*sum(cumulative.values())


@cache
def operator(jets):
    """Apply the input shifts, then the n antisymmetric derivative pairs."""
    n = len(jets)-1
    U, V = map(sum, zip(*jets))
    ans = defaultdict(F)
    for split in product(*(tuple(product(range(u+1), range(v+1))) for u, v in jets)):
        a, b = map(sum, zip(*split))
        pairs = tuple((x+y, u+v-x-y) for (u, v), (x, y) in zip(jets, split))
        coef = moment(pairs)
        for (u, v), (x, y) in zip(jets, split):
            coef *= comb(u, x)*comb(v, y)
        for r in range(n+1):
            ans[a+n-r, b+r, U-a+r, V-b+n-r] += (-1)**r*comb(n, r)*coef
    return tuple((j, w) for j, w in ans.items() if w)


def C(i, j, k):
    return (j-i)*(k-i)*(k-j)//2


@cache
def physical_vector(x):
    species, i = x
    terms = []
    for j, k in permutations(range(3), 2):
        if not C(i, j, k):
            continue
        if species == 'c':
            terms.append((('c', j), ('c', k), C(i, j, k)))
        else:
            terms.append((('c', j), ('f', k), C(k, i, j)))
            terms.append((('f', k), ('c', j), C(k, i, j)))
    return terms


@cache
def superfields(x):
    # c,b and two matter types: an SU(2) adjoint (indices 0..2)
    # and a singlet (3).  i t_A^J_I = -C^J_AI.
    species, i = x
    out = []
    def add_pair(u, v, value):
        if value:
            out.append((u,v,value))
            parity = (u[0] in ('c', 'beta'))*(v[0] in ('c', 'beta'))
            out.append((v,u,(-1)**parity*value))
    if species=='c':
        for j,k in combinations(range(3),2):
            add_pair(('c',j), ('c',k), C(i,j,k))
    elif species=='b':
        for j,k in product(range(3),repeat=2):
            add_pair(('c',j), ('b',k), C(k,i,j))
            add_pair(('gamma',j), ('beta',k), -C(j,i,k))
    elif species=='gamma' and i!=3:
        for j,k in product(range(3),repeat=2):
            add_pair(('c',j), ('gamma',k), -C(k,j,i))
    elif species=='beta':
        # bar W = y gamma_3 (gamma_0^2 + gamma_1^2 + gamma_2^2)/2.
        if i==3:
            for j in range(3):
                out.append((('gamma',j),('gamma',j),-1))
        else:
            for j,k in product(range(3),repeat=2):
                add_pair(('c',j), ('beta',k), C(i,j,k))
            add_pair(('gamma',3), ('gamma',i), -1)
    return out


@cache
def abelian(x):
    # i times charges 1, -1, 0. Strip one i per gauge vertex.
    # bar W = y gamma_0 gamma_1 gamma_2.
    species, i = x
    charge = (1, -1, 0)
    terms = []
    if species=='b':
        for j in (0, 1):
            terms.extend([(('gamma',j), ('beta',j), charge[j]),
                          (('beta',j), ('gamma',j), charge[j])])
    elif species=='gamma':
        terms.extend([(('c',0),x,charge[i]), (x,('c',0),charge[i])])
    elif species=='beta':
        terms.extend([(('c',0),x,-charge[i]), (x,('c',0),charge[i])])
        for j,k in permutations(sorted({0,1,2}-{i})):
            terms.append((('gamma',j),('gamma',k),-1))
    return terms


@cache
def chain(inputs):
    if len(inputs) == 1:
        return vertex(inputs[0])
    out = defaultdict(int)
    for left, end, a in chain(inputs[:-1]):
        for start, right, b in vertex(inputs[-1]):
            if end[1] == start[1]:
                out[left, right] += a*b*M.get((end[0],start[0]),0)
    return tuple((x, y, v) for (x, y), v in out.items() if v)


def sign(sequence):
    odd = [i for i in sequence if i[0] in ('c','beta')]
    return (-1)**sum(i>j for i, j in combinations(odd, 2))


def add(out, word, coeff):
    ghosts = [x for x in word if x[0] in ('c','beta')]
    if len(set(ghosts))==len(ghosts):
        out[tuple(sorted(word))] += coeff*sign(word)


@cache
def act(n, word):
    out = defaultdict(F)
    indices = range(len(word))
    for r in permutations(indices, n+1):
        rest = tuple(i for i in indices if i not in r)
        perm_sign = sign([(word[i][0], i) for i in r+rest])
        tail = tuple(word[i] for i in rest)
        for l, h, t in chain(tuple(word[i][:2] for i in r)):
            for (a, b, u, v), w in operator(tuple(word[i][2:] for i in r)):
                add(out, (l+(a,b), h+(u,v))+tail, perm_sign*t*w/2)
    return {key:v for key, v in out.items() if v}


def compose(i, j, word):
    out = defaultdict(F)
    for middle, coeff in act(j, word).items():
        for end, c in act(i, middle).items():
            out[end] += c*coeff
    return {k:v for k,v in out.items() if v}


def square(n, word):
    terms = [compose(i, n-i, word) for i in range(n+1)]
    outputs = sorted(set().union(*terms))
    for out in outputs:
        values = [term.get(out, 0) for term in terms]
        assert sum(values)==0, (n, word, out, values)
    return [len(t) for t in terms], terms, outputs


if __name__ == "__main__":
    for n in range(6):
        assert moment(((0,0),)*(n+1)) == F(1, fac(n)**2*fac(n+1))
    assert moment(((1,0),(0,0))) == F(1,3)
    assert moment(((0,1),(0,0))) == F(1,6)
    vertex = physical_vector
    M = {('c','f'):4, ('f','c'):-4}
    words = [
        (('f',0,1,0), ('f',1,0,1), ('f',2,0,0)),
        (('c',0,0,1), ('f',0,1,0), ('f',1,0,0)),
        (('f',0,1,0), ('f',1,0,0), ('f',0,0,1), ('f',2,0,0)),
        (('f',0,1,0), ('f',1,0,0), ('f',0,0,1), ('f',2,0,0), ('f',1,0,0)),
    ]
    for j, w in enumerate(words):
        for n in range(min(5,len(w))):
            sizes, terms, outputs = square(n, w)
            print('vector word',j+1,'order',n,'supports',sizes,'sum 0')
            if j==2 and n==3:
                out = (('c',0,0,3), ('c',1,0,1), ('f',1,4,0))
                values=[t[out] for t in terms]
                assert values==[F(-4,405),F(2,15),F(-26,405),F(-8,135)]
                assert all(sum(values)-2*v for v in values)
                print('  witness',out,[str(t) for t in values], 'single flips detected')
            if n==4:
                assert min(sizes)>0 and terms[-1]
    # Switch coordinates. Keep the gauge and superpotential channels
    # distinct by counting the matter letters and output species.
    act.cache_clear()
    chain.cache_clear()
    vertex = superfields
    M = {('c','b'):-1, ('b','c'):1, ('gamma','beta'):-1, ('beta','gamma'):1}
    words = [
        (('gamma',0,0,1), ('beta',1,0,0), ('b',0,1,0), ('b',2,0,0)),
        (('beta',0,0,1), ('beta',1,0,0), ('b',0,1,0), ('b',2,0,0)),
        (('beta',3,0,1), ('beta',0,1,0), ('b',1,0,0), ('b',0,0,0)),
        (('beta',0,1,0), ('beta',1,0,0), ('beta',2,0,1), ('b',1,0,0)),
    ]
    for j,w in enumerate(words):
        for n in range(4):
            sizes,terms,outputs=square(n,w)
            print('matter word',j+1,'order',n,'supports',sizes,'sum 0')

            if j<3 and n==3:
                assert min(sizes)>0
    act.cache_clear()
    chain.cache_clear()
    vertex = abelian
    words = [
        (('gamma',0,1,0), ('beta',0,0,1), ('b',0,0,0), ('b',0,0,1)),
        (('beta',0,1,0), ('beta',1,0,1), ('b',0,0,0), ('b',0,0,1)),
        (('beta',2,0,0), ('beta',0,0,1), ('b',0,1,0), ('b',0,0,0)),
    ]
    for j,w in enumerate(words):
        for n in range(4):
            sizes,terms,outputs=square(n,w)
            print('U(1) word',j+1,'order',n,'supports',sizes,'sum 0')
            if n==3:
                assert all(sizes[1:]) and (j!=2 or sizes[0])
