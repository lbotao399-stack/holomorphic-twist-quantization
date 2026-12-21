"""Exact polynomial Q_n on bottom holomorphic jets in Paper III superfield coordinates.

Letters: ('c'|'b'|'gamma'|'beta', index, plus_jet, minus_jet); unscaled derivatives.
Gauge coefficients: C[A,B,C] = g C^A_BC, rho[A,J,I] = i g (t_A)^J_I.
Wbar[(i1,...,ik)] is the actual coefficient of gamma_i1 ... gamma_ik.
Use exact real or complex coefficients (e.g. fractions or SymPy scalars).
Each result is the coefficient after removing (32 pi^2)^(-n). If one removes
g or i from vertex data for a test, retain the corresponding vertex counts.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from itertools import combinations, permutations, product
from period import kernel

M = {'c': ('b',-1), 'b': ('c',1), 'gamma': ('beta',-1), 'beta': ('gamma',1)}
ODD = {'c','beta'}


def koszul(word):
    odd = [x for x in word if x[0] in ODD]
    return (-1)**sum(x>y for x,y in combinations(odd,2))


def permutation_sign(word, order):
    """Parity of a permutation of positions, before canonicalizing any letters."""
    odd = [i for i in order if word[i][0] in ODD]
    return (-1)**sum(i>j for i,j in combinations(odd,2))


def add(total, word, coefficient):
    odd = [x for x in word if x[0] in ODD]
    if len(odd)==len(set(odd)):
        total[tuple(sorted(word))] += coefficient*koszul(word)


def tidy(total):
    return {w:c for w,c in total.items() if c}


def paths(seq, slots):
    """Cut seq into ordered arms, quotienting the arm permutations."""
    if not seq:
        yield ()
    for r in range(1, min(slots,len(seq))+1):
        for breaks in combinations(range(1,len(seq)),r-1):
            heads = (0,)+breaks
            if list(map(seq.__getitem__,heads))==sorted(map(seq.__getitem__,heads)):
                yield tuple(seq[i:j] for i,j in zip(heads,breaks+(len(seq),)))


@lru_cache(maxsize=4096)
def fan(jets):
    # A fan is a one-arm integral with one free leg at the initial vertex.
    return kernel(jets[0], (jets[1:],) if len(jets)>1 else (), 1 if len(jets)>1 else 2)


class Charge:
    # A marked line changes only the momentum moment.
    kernel = staticmethod(kernel)
    fan = staticmethod(fan)

    def __init__(self, C, rho, Wbar, cubic_as_chain=False):
        S = defaultdict(lambda:defaultdict(int))
        def pair(x,y,z,c):
            S[x][y,z] += c
            S[x][z,y] += (-1 if y[0] in ODD and z[0] in ODD else 1)*c

        for (a,b,c),v in C.items():
            S['c',a][('c',b),('c',c)] += v
            pair(('b',b),('c',c),('b',a),v)
        for (a,j,i),v in rho.items():
            pair(('gamma',i),('c',a),('gamma',j),v)
            pair(('beta',j),('c',a),('beta',i),-v)
            pair(('b',a),('gamma',j),('beta',i),v)
        self.potentials = {}
        if cubic_as_chain and any(len(m)>3 for m in Wbar):
            raise ValueError("chain cross-check requires degree at most three")
        for monomial, coeff in Wbar.items():
            if len(monomial)==3 and cubic_as_chain:
                for i,j,k in permutations(monomial):
                    S['beta',i][('gamma',j),('gamma',k)] -= coeff
            elif monomial and coeff:
                self.potentials[monomial] = coeff
        self.S = {x:tuple((y,z,c) for (y,z),c in d.items() if c) for x,d in S.items()}
        # Caches belong to this theory, not to the class.
        self.chain = lru_cache(maxsize=8192)(self._chain)
        self.arm = lru_cache(maxsize=8192)(self._arm)
        self.act = lru_cache(maxsize=4096)(self._act)

    def _chain(self, xs):
        if len(xs)==1:
            return self.S.get(xs[0],())
        out = defaultdict(int)
        for l, (kind, i), v in self.chain(xs[:-1]):
            target, sign = M[kind]
            for a,r,c in self.S.get(xs[-1],()):
                if a==(target,i):
                    out[l,r] += sign*v*c
        return tuple((l,r,v) for (l,r),v in out.items() if v)

    def _arm(self, i, xs):
        # S_W emits gamma_i, whose edge pairs with beta^i with coefficient -1.
        return tuple((r,-v) for l,r,v in self.chain(xs) if l==('beta',i))

    def _potential(self, word, order, tail, sign, total, restrict_arms):
        root = word[order[0]]
        if root[0]!='beta' or any(word[i][0] not in ('b', 'beta') for i in order[1:]):
            return
        for fields, coeff in self.potentials.items():
            if len(fields)<3 and len(order)>1:
                continue
            for arms in paths(order[1:],len(fields)-1):
                if restrict_arms is not None and len(arms)!=restrict_arms:
                    continue
                types = [tuple(word[s][:2] for s in arm) for arm in arms]
                options = [[j for j,f in enumerate(fields) if f==root[1]]]
                for xs in types:
                    options.append([j for j,f in enumerate(fields) if self.arm(f,xs)])
                if not all(options):
                    continue
                for assigned in product(*options):
                    if len(set(assigned))!=len(assigned):
                        continue
                    free = tuple(('gamma',i) for j,i in enumerate(fields) if j not in assigned)
                    rows = [self.arm(fields[j],xs) for j,xs in zip(assigned[1:],types)]
                    if not all(rows):
                        continue
                    powers = tuple(tuple(word[s][2:] for s in arm) for arm in arms)
                    for tips in product(*rows):
                        letters = free + tuple(x for x,v in tips)
                        weight = -sign*coeff
                        for x,v in tips:
                            weight *= v
                        for jets,w in self.kernel(root[2:],powers,len(free)):
                            outputs = tuple(x+y for x,y in zip(letters,jets))
                            add(total, outputs+tail, weight*w)

    def _act(self, n, word, restrict_arms=None):
        """Act before sorting the input. restrict_arms selects a potential topology."""
        if n<0:
            raise ValueError("negative loop order")
        total = defaultdict(int)
        indices = range(len(word))
        for order in permutations(indices,n+1):
            rest = tuple(i for i in indices if i not in order)
            sign = permutation_sign(word, order+rest)
            tail = tuple(word[i] for i in rest)
            if restrict_arms is None:
                for l,r,v in self.chain(tuple(word[i][:2] for i in order)):
                    for (p,q),w in self.fan(tuple(word[i][2:] for i in order)):
                        add(total, (l+p,r+q)+tail, F(sign,2)*v*w)
            if self.potentials:
                self._potential(word,order,tail,sign,total,restrict_arms)
        return tidy(total)

    def linear(self,n,terms,restrict_arms=None):
        out = defaultdict(int)
        for w,c in terms.items():
            for x,v in self.act(n,w,restrict_arms).items():
                out[x]+=v*c
        return tidy(out)

    def square(self,n,word):
        terms = [self.linear(i,self.act(n-i,word)) for i in range(n+1)]
        total = defaultdict(int)
        for term in terms:
            for w,c in term.items():
                total[w]+=c
        return terms,tidy(total)


def physical_scale(word):
    """External coefficient. Substitute f_tilde=-4 b, psi_tilde=i sqrt(2) beta."""
    from sympy import I,sqrt
    return (-4)**sum(x[0]=='b' for x in word) * (I*sqrt(2))**sum(x[0]=='beta' for x in word)


def physical_row(theory,n,word):
    """Input/output names b,beta now stand for f_tilde,psi_tilde; c jets unchanged."""
    from sympy import pi, simplify
    return {w:simplify(v*physical_scale(word)/physical_scale(w)/(32*pi**2)**n)
            for w,v in theory.act(n,word).items()}
