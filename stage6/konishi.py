"""Stage 6: the one-loop anomaly (Konishi) wheel of a charged chiral multiplet
in a gauge background, as an exact polynomial numerator in the loop and
external momenta, on two sides:

  phys : all matter fields, physical gauge q^2 H0^-1
  hol  : matter restricted to the holomorphic fields, gauge dbar^*

Theta(c, V, V) = int d^4q/(2pi)^4  sum over orderings (X,Y,Z) of (A,B,C) of
     d_G^(2) d_G^(3) ( {I_Z, I_X}^(1) I_Y ) * exp(-eps k1^2) C(k2) C(k3),
with k1 = q the marked edge, k2 = k1 + p_X, k3 = k2 + p_Y.

Counting (corrected in stage 11): the orderings (X,Y,Z) and (Z,Y,X) are the same graphs with
the loop momentum reversed, so Theta is HALF the sum over the six orderings stored here
(equivalently the sum over the three cyclic ones); integrate.py applies the factor.
"""
import itertools, time, pickle
from matter import *
from setup3 import split_data, w1, w2, v1, v2

PV = [[Poly.var(4 * blk + i) for i in range(4)] for blk in range(3)]     # q, b, c as Poly 4-tuples
SV = [[BASE[4 * blk + i] for i in range(4)] for blk in range(3)]          # the same as sympy symbols
neg4 = lambda t: tuple(-x for x in t)
add4 = lambda a, b: tuple(x + y for x, y in zip(a, b))
PEXT = {"A": (neg4(add4(PV[1], PV[2])), [-(x + y) for x, y in zip(SV[1], SV[2])]),
        "B": (tuple(PV[1]), list(SV[1])), "C": (tuple(PV[2]), list(SV[2]))}
BG0 = 6 * NM
BGGEN = {"A": {0: BG0, 8: BG0 + 11, 9: BG0 + 12},                               # c(A), lamb_1(A), lamb_2(A)
         "B": {**{1 + mu: BG0 + 1 + mu for mu in range(4)}, 7: BG0 + 5},        # V_mu(B), D(B)
         "C": {**{1 + mu: BG0 + 6 + mu for mu in range(4)}, 7: BG0 + 10}}       # V_mu(C), D(C)


def wv_subs(ks):
    q1, q2, q3, q4 = ks
    return {w1: -q3 + sp.I * q4, w2: -(q1 + sp.I * q2), v1: -(q3 + sp.I * q4), v2: -(q1 - sp.I * q2)}


def setup():
    par = MPAR * 6 + [1] + [0] * 10 + [1, 1]
    pairs_e = []
    for e in range(3):
        pe = []
        for A in range(8):
            pe.append((2 * e * NM + A, (2 * e + 1) * NM + AF + A))
            pe.append(((2 * e + 1) * NM + A, 2 * e * NM + AF + A))
        pairs_e.append(pe)
    S = Space(par, [p for pe in pairs_e for p in pe])
    Se = [Space(par, pe) for pe in pairs_e]
    names, ns = solve_couplings()
    x = ns[0]
    nrm = gq(1) / x[names.index("psib sigb V psi")]
    coup = {k: v * nrm for k, v in zip(names, x)}
    return S, Se, coup, split_data("chiral")


def wheel(order, side, S, Se, coup, d):
    T = structures()
    X, Y, Z = order
    kP = [tuple(PV[0])]; kS = [list(SV[0])]
    for leg in (X, Y):
        kP.append(add4(kP[-1], PEXT[leg][0])); kS.append([a + b for a, b in zip(kS[-1], PEXT[leg][1])])
    one = Poly.const(1)

    def vert(leg, i, j):                   # background leg on the edge from mode k_i to mode k_j
        out = {}
        for name, cf in coup.items():
            v = vertex(S, T[name], (2 * j + 1) * NM, 2 * i * NM, kP[j], kP[i], BGGEN[leg], PEXT[leg][0], one)
            if v:
                out = S.add(out, S.scale(cf, v))
        return out
    IX, IY, IZ = vert(X, 0, 1), vert(Y, 1, 2), vert(Z, 2, 0)

    def lifted(key, modes):
        Tm = {}
        for e in modes:
            for sgn, base in ((1, 2 * e * NM), (-1, (2 * e + 1) * NM)):
                cols = matrix_at(d[key], wv_subs([sgn * k for k in kS[e]]))
                for j, col in cols.items():
                    if col:
                        Tm[base + j] = {base + i: c for i, c in col.items()}
        return Tm
    if side == "hol":
        U = {g: {g: one} for g in range(S.n)}
        for g, col in lifted("Pi", range(3)).items():
            U[g] = col
        for e in range(3):                                   # columns of Pi that vanish
            for base in (2 * e * NM, (2 * e + 1) * NM):
                for j in range(NM):
                    if base + j not in lifted_keys(d, kS, e, base):
                        U[base + j] = {}
        R = S.automorphism(U)
        IX, IY, IZ = R(IX), R(IY), R(IZ)
    gkey = "GH" if side == "hol" else "G0"
    E1 = bracket(Se[0], IZ, IX)
    prod = S.mul(E1, IY)

    def contraction(e):
        DG = S.derivation(lifted(gkey, [e]), 1)
        D0 = Se[e].laplacian(1)
        return lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))
    W = contraction(1)(contraction(2)(prod))
    assert all(g >= BG0 for mono in W for g in mono), "matter legs left over"
    return W, kS


_cache = {}
def lifted_keys(d, kS, e, base):
    key = (id(d), e, base)
    if key not in _cache:
        sgn = 1 if (base // NM) % 2 == 0 else -1
        cols = matrix_at(d["Pi"], wv_subs([sgn * k for k in kS[e]]))
        _cache[key] = {base + j for j, col in cols.items() if col}
    return _cache[key]


if __name__ == "__main__":
    t0 = time.time()
    S, Se, coup, d = setup()
    out = {}
    for side in ("phys", "hol"):
        for order in itertools.permutations("ABC"):
            _cache.clear()
            W, kS = wheel(order, side, S, Se, coup, d)
            out[(side, order)] = {mono: cf.sym() for mono, cf in W.items()}
            degs = {sp.Poly(v, *BASE).total_degree() for v in out[(side, order)].values()} if W else set()
            print(f"{side} {''.join(order)}: {len(W)} background monomials, numerator degrees {sorted(degs)}  ({time.time()-t0:.0f}s)", flush=True)
    pickle.dump(out, open(os.path.join(HERE6, "wheels.pkl"), "wb"))
