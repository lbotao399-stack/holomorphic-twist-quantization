"""Analysis of out/ct_ff.json: poles of the glueball kappa^{AB} f_A f_B per diagram, in units of
epsilon-hat = g^2 C_2/(16 pi^2 eps) (su(3), C_2 = 6 in the tr(t t) = delta normalization), against the tree-level
matrix elements of kappa f f (VV) and kappa f_lin f^(2) (VVV).  Prediction from the singular identity:
    pole(VV) = pi2 * tree(kappa f f),   pole(VVV) = pi3 * tree(kappa f_lin f^(2)),   pi3 = 2 + 2 pi2."""
import json, sys
import numpy as np, sympy as sp
import pdiag as P
MD = P.MD
C2 = 6.0
d = json.load(open(P.HERE / "out" / "ct_ff.json"))
def contract_AB(fp, free):
    T = P.to_tensor(fp, ["A", "B"] + free)
    return {m: np.einsum("aa...->...", v) for m, v in T.items()}
def load(ch, filt=None):
    out = {}
    for lab, ent in d[ch].items():
        if filt and not filt(lab): continue
        for ck, e in ent.items():
            ckt = json.loads(ck); ckt = (tuple(tuple(x) for x in ckt[0]), tuple(tuple(x) for x in ckt[1]))
            out[(lab, ckt)] = sp.sympify(e)
    return out
# tree of kappa f f in (V,V) and of kappa f_lin f_nl in (V,V,V)
ff = MD.product(MD.f_part("A"), MD.f_part("B"), "ff").terms
ext2 = [("V", 0, "C"), ("V", 1, "D")]; ext3 = [("V", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]
t2 = P.tree(ff, ext2, 0)
t3 = P.tree(ff, ext3, 1)
T2 = contract_AB(t2, ["C", "D"]); T3 = contract_AB(t3, ["C", "D", "E"])
# kappa f_lin f_nl alone = half of the order-g tree of kappa f f (two letters)
T3h = {m: 0.5 * v for m, v in T3.items()}
for ch, ext, Texp, name in [("g2_VV", ["C", "D"], T2, "kappa f f"), ("g3_VVV", ["C", "D", "E"], T3h, "kappa f_lin f2")]:
    allp = {}
    tot = None
    rows = []
    for lab, ent in d[ch].items():
        fp = {}
        for ck, e in ent.items():
            ckt = json.loads(ck); ckt = (tuple(tuple(x) for x in ckt[0]), tuple(tuple(x) for x in ckt[1]))
            fp[ckt] = sp.sympify(e)
        T = contract_AB(fp, ext)
        r, res = P.ratio(T, Texp)
        nrm = max([np.abs(v).max() for v in T.values()] + [0])
        if nrm < 1e-12: continue
        rows.append((lab, r / C2 if r is not None else None, res, nrm))
        for m, v in T.items():
            allp[m] = allp.get(m, 0) + v
    print("=== channel", ch, "vs", name)
    for lab, r, res, nrm in rows:
        print("  %-70s ratio/eps-hat = %s  resid %.2e  (norm %.2e)" % (lab[:70], np.round(r, 6) if r is not None else None, res, nrm))
    r, res = P.ratio(allp, Texp)
    print("  TOTAL ratio/eps-hat =", np.round(r / C2, 8), " residual", res)
