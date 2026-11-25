"""Stage 11: the one-loop supercharge on the Konishi operator, computed directly
in the physical theory.

Setting (stage 6): a chiral multiplet of unit charge in a background Abelian vector
multiplet, twisted at xi0 = (1,0); all matter fields; gauge G0 = q^2 H0^-1.

The operator   O = phib (psi_1 + Fb^+)   is the closed representative of the on-shell
operator phib psi_1.  It is coupled to an odd source eta.  The eta-linear one-loop
defect of the master equation is the sum of the wheels with the three vertices

        eta O (leg A),      I_B,      I_C          (legs B, C: the ghost c or the gaugino lamb)

with one marked edge carrying exp(-eps q^2) - 1 and two propagators C(k).  This script
computes the exact numerators of all six orderings, on two sides:

  phys : all matter fields, gauge G0
  hol  : the vertices restricted to the holomorphic fields, gauge dbar^*

An ordering (X, Y, Z) puts the marked edge between Z and X and routes the loop momentum
Z -> X -> Y.  The ordering (Z, Y, X) is the same set of graphs with the loop momentum
reversed, so the defect is the sum over the three cyclic orderings, or half the sum over
all six (integrate_direct.py checks that the two halves are equal).
"""
import sys, os, itertools, time, pickle, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage6"))
from matter import *
from setup3 import split_data, w1, w2, v1, v2

PV = [[Poly.var(4 * blk + i) for i in range(4)] for blk in range(3)]     # q, b, c as Poly 4-tuples
SV = [[BASE[4 * blk + i] for i in range(4)] for blk in range(3)]          # the same as sympy symbols
neg4 = lambda t: tuple(-x for x in t)
add4 = lambda a, b: tuple(x + y for x, y in zip(a, b))
PEXT = {"A": (neg4(add4(PV[1], PV[2])), [-(x + y) for x, y in zip(SV[1], SV[2])]),
        "B": (tuple(PV[1]), list(SV[1])), "C": (tuple(PV[2]), list(SV[2]))}
BG0 = 6 * NM
ETA = BG0                                                                  # the source, odd
BGGEN = {"B": {0: BG0 + 1, 8: BG0 + 2, 9: BG0 + 3},                        # c(B), lamb_1(B), lamb_2(B)
         "C": {0: BG0 + 4, 8: BG0 + 5, 9: BG0 + 6}}                        # c(C), lamb_1(C), lamb_2(C)
BGNAME = {ETA: "eta", BG0 + 1: "c(B)", BG0 + 2: "lamb1(B)", BG0 + 3: "lamb2(B)",
          BG0 + 4: "c(C)", BG0 + 5: "lamb1(C)", BG0 + 6: "lamb2(C)"}
OPS = {"phib psi1": [(1, [bg(10), m(PHIB), m(PSI)])],
       "phib Fb+": [(1, [bg(10), m(PHIB), m(AF + FB)])]}


def wv_subs(ks):
    q1, q2, q3, q4 = ks
    return {w1: -q3 + sp.I * q4, w2: -(q1 + sp.I * q2), v1: -(q3 + sp.I * q4), v2: -(q1 - sp.I * q2)}


def setup():
    par = MPAR * 6 + [1] * 7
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
    assert len(ns) == 1
    x = ns[0]
    nrm = gq(1) / x[names.index("psib sigb V psi")]
    coup = {k: v * nrm for k, v in zip(names, x)}
    return S, Se, coup, split_data("chiral")


def closed_operator(d):
    """the free twisted differential on coordinates: D(z^I) = sum_J z^J M[J, I]"""
    names, M = d["names"], d["M"]
    col = lambda nm: M[:, names.index(nm)]
    out = {"coordinates": list(names)}
    out["D phib = 0"] = all(sp.expand(e) == 0 for e in col("phib"))
    out["D psi1"] = {names[i]: str(e) for i, e in enumerate(col("psi1")) if sp.expand(e) != 0}
    out["D Fb^+"] = {names[i]: str(e) for i, e in enumerate(col("Fb^+")) if sp.expand(e) != 0}
    out["D (psi1 + Fb^+) = 0"] = all(sp.expand(e) == 0 for e in (col("psi1") + col("Fb^+")))
    return out


def wheel(order, side, opname, S, Se, coup, d):
    T = structures()
    X, Y, Z = order
    kP = [tuple(PV[0])]; kS = [list(SV[0])]
    for leg in (X, Y):
        kP.append(add4(kP[-1], PEXT[leg][0])); kS.append([a + b for a, b in zip(kS[-1], PEXT[leg][1])])
    one = Poly.const(1)

    def vert(leg, i, j):                   # external leg on the edge from mode k_i to mode k_j
        out = {}
        if leg == "A":
            return vertex(S, OPS[opname], (2 * j + 1) * NM, 2 * i * NM, kP[j], kP[i], {10: ETA}, PEXT["A"][0], one)
        for name, cf in coup.items():
            v = vertex(S, T[name], (2 * j + 1) * NM, 2 * i * NM, kP[j], kP[i], BGGEN[leg], PEXT[leg][0], one)
            if v:
                out = S.add(out, S.scale(cf, v))
        return out
    IX, IY, IZ = vert(X, 0, 1), vert(Y, 1, 2), vert(Z, 2, 0)

    def lifted(key, modes):
        Tm, zero = {}, set()
        for e in modes:
            for sgn, base in ((1, 2 * e * NM), (-1, (2 * e + 1) * NM)):
                cols = matrix_at(d[key], wv_subs([sgn * k for k in kS[e]]))
                for j in range(NM):
                    col = cols.get(j)
                    if col:
                        Tm[base + j] = {base + i: c for i, c in col.items()}
                    else:
                        zero.add(base + j)
        return Tm, zero
    if side == "hol":
        U = {g: {g: one} for g in range(S.n)}
        Tm, zero = lifted("Pi", range(3))
        U.update(Tm)
        for g in zero:
            U[g] = {}
        R = S.automorphism(U)
        IX, IY, IZ = R(IX), R(IY), R(IZ)
    gkey = "GH" if side == "hol" else "G0"
    E1 = bracket(Se[0], IZ, IX)
    prod = S.mul(E1, IY)

    def contraction(e):
        DG = S.derivation(lifted(gkey, [e])[0], 1)
        D0 = Se[e].laplacian(1)
        return lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))
    W = contraction(1)(contraction(2)(prod))
    assert all(g >= BG0 for mono in W for g in mono), "matter legs left over"
    return W


if __name__ == "__main__":
    t0 = time.time()
    S, Se, coup, d = setup()
    log = {"couplings": {k: repr(v) for k, v in coup.items()}, "operator": closed_operator(d)}
    for k, v in log["operator"].items():
        print(k, ":", v)
    out = {}
    for side in ("phys", "hol"):
        for opname in OPS:
            for order in itertools.permutations("ABC"):
                W = wheel(order, side, opname, S, Se, coup, d)
                out[(side, opname, order)] = {mono: cf.sym() for mono, cf in W.items()}
                degs = sorted({sp.Poly(v, *BASE).total_degree() for v in out[(side, opname, order)].values()}) if W else []
                legs = sorted({" ".join(BGNAME[g] for g in mono) for mono in W})
                line = f"{side} | {opname} | {''.join(order)}: {len(W)} monomials, numerator degrees {degs}"
                print(line, f"({time.time() - t0:.0f}s)", flush=True)
                log[f"{side} | {opname} | {''.join(order)}"] = {"numerator degrees": degs, "legs": legs}
    pickle.dump(out, open(os.path.join(HERE, "wheels.pkl"), "wb"))
    json.dump(log, open(os.path.join(HERE, "konishi_direct.json"), "w"), indent=1)
