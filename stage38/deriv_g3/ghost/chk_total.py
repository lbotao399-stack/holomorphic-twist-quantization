"""raw-data check: word A + word B = d_{+b}(f_A f_B) on the engine two-site data (exact, k = i); the "lift" lines compare colour keys, which is
   inconclusive (me() uses non-canonical dummy labels); the numerical statement Delta = C_A + C_B mod image is in verdict.py"""
import sys; sys.path.insert(0, "."); sys.path.insert(0, "ghost")
import sympy as sp, ghost38 as G
A, BS, L, T = G.A, G.BS, G.L, G.T
LG = L.LEGS
b = 0
def diff(cdA, cdB, cd0, nleg, k):
    P = sum(LG[i]["p"][b] for i in range(nleg))
    out = {}
    for key in set(cdA) | set(cdB) | set(cd0):
        e = sp.expand(sp.sympify(cdA.get(key, 0)) + sp.sympify(cdB.get(key, 0)) - k * P * sp.sympify(cd0.get(key, 0)))
        if e != 0:
            out[key] = e
    return out
def nrm(cd):
    return len(cd), sum(len(sp.Add.make_args(e)) for e in cd.values())
res = {}
for order in (2, 3):
    fams = {pat: A.files(pat, b)[order - 2] if pat != "0" else A.files("0", 0)[order - 2] for pat in ("A", "B", "0")}
    D = {pat: A.load_total(f)[2] for pat, f in fams.items()}
    TOT = {pat: A.load_total(f)[0] for pat, f in fams.items()}
    nleg = order
    for k in (1, -1, sp.I, -sp.I):
        print("order", order, "k", k, "two-site", nrm(diff(D["A"], D["B"], D["0"], nleg, k)), "total", nrm(diff(TOT["A"], TOT["B"], TOT["0"], nleg, k)), flush=True)
    ext = G.EXT2 if order == 2 else G.EXT3
    lA, lB, l0 = A.me(BS.lift("A", b), ext), A.me(BS.lift("B", b), ext), A.me(BS.lift0(), ext)
    for k in (1, -1, sp.I, -sp.I):
        print("order", order, "k", k, "lift", nrm(diff(lA, lB, l0, nleg, k)), flush=True)
    print("sizes", {p: nrm(D[p]) for p in D}, flush=True)
