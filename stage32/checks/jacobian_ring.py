"""Stage 32 check: derivative-free antichiral potential classes of the twisted Wess-Zumino model.

For a superpotential W(gamma) in n antichiral variables, Proposition prop:jac-test of
deformations.tex shows: if the potential  int Omega ^ [P(gamma)]_(0,2)  is s_hol-exact then
P lies in J + K, where J = (d_1 W, ..., d_n W) is the Jacobian ideal and
K = {Q : d_i Q in J for every i}.  Conversely every element of J is exact.  For quasi-homogeneous
W the Euler identity gives K in J + C, so the classes are Jac(W)/C, of dimension mu - 1.

This script works in the local ring C[[x]] truncated at m^N (exact rational arithmetic) and prints
  mu   = dim C[[x]]/J            (Milnor number)
  tau  = dim C[[x]]/(W, J)       (Tjurina number; mu != tau iff W is not quasi-homogeneous)
  gap  = dim (J + K + C)/(J + C) (zero for quasi-homogeneous W)
for several W, at two truncation orders to show stabilization.  Exact; runs in seconds.
"""
from fractions import Fraction
from itertools import combinations_with_replacement
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def monomials(n, N):
    """Exponent tuples of total degree < N."""
    out = []
    for d in range(N):
        for c in combinations_with_replacement(range(n), d):
            e = [0] * n
            for i in c:
                e[i] += 1
            out.append(tuple(e))
    return out


def mul(p, q, N):
    r = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            if sum(e) < N:
                r[e] = r.get(e, 0) + c1 * c2
    return {e: c for e, c in r.items() if c != 0}


def deriv(p, i):
    r = {}
    for e, c in p.items():
        if e[i] > 0:
            e2 = list(e); e2[i] -= 1
            r[tuple(e2)] = r.get(tuple(e2), 0) + c * e[i]
    return {e: c for e, c in r.items() if c != 0}


class Echelon:
    """Incremental reduced row echelon basis of a subspace of the span of monomials."""

    def __init__(self):
        self.rows = {}  # pivot monomial -> row (dict), pivot coefficient 1

    def reduce(self, v):
        v = {e: Fraction(c) for e, c in v.items() if c != 0}
        changed = True
        while changed:
            changed = False
            for piv, row in self.rows.items():
                c = v.get(piv, 0)
                if c != 0:
                    for e, rc in row.items():
                        v[e] = v.get(e, 0) - c * rc
                        if v[e] == 0:
                            del v[e]
                    changed = True
        return v

    def add(self, v):
        v = self.reduce(v)
        if not v:
            return False
        piv = min(v.keys(), key=lambda e: (sum(e), e))
        c = v[piv]
        v = {e: x / c for e, x in v.items()}
        for p2 in list(self.rows):
            r = self.rows[p2]
            cc = r.get(piv, 0)
            if cc != 0:
                for e, x in v.items():
                    r[e] = r.get(e, 0) - cc * x
                    if r[e] == 0:
                        del r[e]
        self.rows[piv] = v
        return True

    def dim(self):
        return len(self.rows)


def ideal_span(gens, n, N):
    E = Echelon()
    for g in gens:
        for m in monomials(n, N):
            E.add(mul({m: 1}, g, N))
    return E


def kernel_K(W, n, N):
    """K_N = {Q mod m^N : d_i Q in J mod m^(N-1)} as a list of polynomials."""
    J1 = ideal_span([deriv(W, i) for i in range(n)], n, N - 1)
    mons = monomials(n, N)
    # linear map Q -> (NF(d_1 Q), ..., NF(d_n Q)); compute its kernel by elimination on columns
    images = []
    for m in mons:
        img = {}
        for i in range(n):
            r = J1.reduce(deriv({m: 1}, i))
            for e, c in r.items():
                img[(i, e)] = c
        images.append(img)
    # kernel: solve sum_k a_k images[k] = 0; Gaussian elimination tracking combinations
    basis = []  # (pivot key, vector in image space, combination dict)
    kernel = []
    pivots = {}
    for k, img in enumerate(images):
        v = dict(img); comb = {k: Fraction(1)}
        for key in list(v.keys()):
            pass
        changed = True
        while changed:
            changed = False
            for pk, (pv, pc) in pivots.items():
                c = v.get(pk, 0)
                if c != 0:
                    for e, x in pv.items():
                        v[e] = v.get(e, 0) - c * x
                        if v[e] == 0:
                            del v[e]
                    for e, x in pc.items():
                        comb[e] = comb.get(e, 0) - c * x
                        if comb[e] == 0:
                            del comb[e]
                    changed = True
        if not v:
            kernel.append({mons[j]: c for j, c in comb.items()})
        else:
            pk = min(v.keys(), key=str)
            c = v[pk]
            pivots[pk] = ({e: x / c for e, x in v.items()}, {e: x / c for e, x in comb.items()})
    return kernel


def analyse(name, W, n, N):
    J = ideal_span([deriv(W, i) for i in range(n)], n, N)
    total = len(monomials(n, N))
    mu = total - J.dim()
    T = ideal_span([deriv(W, i) for i in range(n)] + [W], n, N)
    tau = total - T.dim()
    JC = ideal_span([deriv(W, i) for i in range(n)], n, N)
    JC.add({tuple([0] * n): 1})
    base = JC.dim()
    for Q in kernel_K(W, n, N):
        JC.add(Q)
    gap = JC.dim() - base
    return {"W": name, "n": n, "N": N, "mu": mu, "tau": tau, "gap": gap,
            "potential_classes_if_qh": mu - 1}


def poly(terms):
    return {tuple(e): Fraction(c) for e, c in terms}


CASES = [
    ("x^3", poly([((3,), 1)]), 1),
    ("x^4", poly([((4,), 1)]), 1),
    ("x^6", poly([((6,), 1)]), 1),
    ("x^3+x^4 (not qh, one variable)", poly([((3,), 1), ((4,), 1)]), 1),
    ("x^3+y^3 (D4)", poly([((3, 0), 1), ((0, 3), 1)]), 2),
    ("x^2 y+y^4 (D5)", poly([((2, 1), 1), ((0, 4), 1)]), 2),
    ("x^3+y^4 (E6)", poly([((3, 0), 1), ((0, 4), 1)]), 2),
    ("x^5+y^5+x^2 y^2 (not qh)", poly([((5, 0), 1), ((0, 5), 1), ((2, 2), 1)]), 2),
]

if __name__ == "__main__":
    out = []
    for name, W, n in CASES:
        for N in ((14, 16) if n == 2 else (12, 14)):
            r = analyse(name, W, n, N)
            print(r, flush=True)
            out.append(r)
    with open(os.path.join(HERE, "jacobian_ring.json"), "w") as f:
        json.dump(out, f, indent=1)
