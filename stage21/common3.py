"""Stage 21: shared helpers for the three-flavour (N=4) engine at numerical momenta.

Import this module first: it puts stage21/phys.py (72 coordinates per mode) into sys.modules as `phys`, so the
Stage 12/17 modules that do `from phys import *` use the three-flavour engine.
"""
import sys, os
HERE21 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE21)
import phys                                              # the three-flavour engine, cached as `phys`
assert phys.NFLAV == 3
sys.path.insert(1, os.path.join(HERE21, "..", "stage17"))
from fan_original import NumModes, at, MOM, neg4, add4   # noqa: E402  (uses the cached phys)
from phys import *                                       # noqa: E402,F401
OUTDIR = HERE21

CHARGE = {}
for f in range(NFLAV):
    b = 12 + 8 * f
    CHARGE[b] = CHARGE[b + 2] = 1                         # phi_f, psi2_f
    CHARGE[NFP + b] = CHARGE[NFP + b + 2] = -1            # phi_f^+, psi2_f^+
charge = lambda mono: sum(CHARGE.get(g % NP, 0) for g in mono)
flavour = lambda A: None if A % NFP < 12 else (A % NFP - 12) // 8 + 1
A_TYPE = {"vector": [1, 4, 5, 7], "chiral": [0, 1, 2, 4]}


def split3():
    c = split_data("chiral")
    return {"vector": split_data("vector"), "chiral1": c, "chiral2": c, "chiral3": c}


def model(name):
    return "vector" if name == "vector" else "chiral"


def make(modes_cols):
    col = dict(modes_cols)
    col.update({neg4(q): (j, i) for q, (i, j) in list(modes_cols.items())})
    md = NumModes(col, NP, PARP, NFP)
    return md, md.S


def lifted(md, ds, key, modes):
    T = {}
    for q in modes:
        base = md.idx[q] * NP
        for name, idxs in BLOCKS:
            for j, colj in at(ds[name][key], q).items():
                if colj:
                    T[base + idxs[j]] = {base + idxs[i]: cf for i, cf in colj.items()}
    return T


def projector(md, ds, modes_proj, key="Pi"):
    S = md.S
    U = {g: {g: gq(1)} for g in range(S.n)}
    for q in modes_proj:
        base = md.idx[q] * NP
        for g in range(base, base + NP):
            U[g] = {}
        for g, c_ in lifted(md, ds, key, [q]).items():
            U[g] = c_
    return S.automorphism(U)


def clean(F):
    return {m_: c for m_, c in F.items() if c}


def acyclic_projector(md, ds, modes):
    S = md.S
    P = projector(md, ds, modes)
    return lambda F: clean(S.add(F, S.scale(-1, P(F))))


def add_typed_projectors(ds):
    import sympy as sp
    for name in list(ds):
        d = ds[name]
        if "PiA" in d:
            continue
        for tag, keep_ in (("A", A_TYPE[model(name)]), ("B", [i for i in range(8) if i not in A_TYPE[model(name)]])):
            mask = sp.zeros(8, 8)
            for i in keep_:
                mask[i, i] = 1
            d["Pi" + tag] = (d["iotap"] * mask * d["pip"]).applyfunc(sp.expand)


def typed_projector(md, ds, modes, tag):
    return projector(md, ds, modes, key="Pi" + tag)


def vertex(md, S, triple, cp, ga, gb):
    md.active = list(triple) + [neg4(q) for q in triple]
    dat = build(md)
    V = gauge_fix(S, total_cubic(S, dat, cp, ga, gb), dat["Psi"])
    want = sorted(md.idx[q] for q in triple)
    md.active = list(md.modes)
    return {mono: cf for mono, cf in V.items() if sorted(g // NP for g in mono) == want}


def _pair_space(md, S, q):
    modes = {md.idx[q], md.idx[neg4(q)]}
    return Space(S.par, [(f, a_) for f, a_ in S.pairs if f // NP in modes])


def line_op(md, S, ds, q, key):
    """-(1/2)[d_G, Delta_0] on the line (q, -q) for the gauge-fixing operator ds[...][key]"""
    D0 = _pair_space(md, S, q).laplacian(1)
    DG = S.derivation(lifted(md, ds, key, [q, neg4(q)]), 1)
    return lambda p: S.scale(Fr(-1, 2), S.add(DG(D0(p)), D0(DG(p))))


def heat_line(md, S, q):
    return _pair_space(md, S, q).laplacian(1)


def names(md, F, mark=None):
    out = set()
    for m_ in F:
        out.add(" ".join(ALLNAMES[g % NP] + ("*" if mark is not None and md.modes[g // NP] == mark else "") for g in m_))
    return sorted(out)
