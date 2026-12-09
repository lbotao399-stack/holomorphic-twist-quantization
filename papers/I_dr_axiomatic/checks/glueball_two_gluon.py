"""Per-graph glueball poles from stage36 out/ct_offshell.json, fitted to the T_ij basis of Paper I (axiomatic) Calc. 6.1.
M_ij = coefficient of B_ij (tree with X_1X_2 -> X_iX_j), divided by the engine Casimir (units alpha/eps)."""
import os, sys
_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
os.chdir(os.path.join(_ROOT, "stage36", "ch3_2_3_5")); sys.path.insert(0, os.getcwd())
import json, warnings
warnings.filterwarnings("ignore")
import numpy as np, sympy as sp
import lib36 as L, ops36 as O, ana_glue as G
d = json.load(open(L.OUT / "ct_offshell.json"))
C2 = L.C2_ENG()
ext = [("V", 0, "C"), ("V", 1, "D")]; free = ["C", "D"]; syms = L.syms_for(ext)
tree = O.me(O.scale(O.contract(O.fN(), O.fN()), -0.25), ext)
S = {str(s): s for s in syms}
X = lambda j, i: S[f"pp{j}_1"]*S[f"Vp{i}_0"] - S[f"pp{j}_0"]*S[f"Vp{i}_1"]
cs = {ck: sp.nsimplify(sp.simplify(e / (X(0, 0)*X(1, 1)))) for ck, e in tree.items()}
assert all(v.free_symbols == set() for v in cs.values()), cs
B = {(i, j): {ck: sp.expand(cv*X(i-1, 0)*X(j-1, 1)) for ck, cv in cs.items()} for i in (1, 2) for j in (1, 2)}
basis = [B[k] for k in sorted(B)]
def fam(lab, ck):
    if lab.startswith("4g"): return "(b2) seagull"
    if lab.startswith("3g|3g"): return "(b3) triangle " + ("bbb" if "bbb" in lab else "bhb")
    return "(a) letter bubble" if ck[1] else "(b1) mixed bubble"     # (a): operator colour tied to an external leg
groups = {}
for lab, ent in d["g2_VV"].items():
    for ck, e in L.to_cdict(ent, "pole").items():
        f = fam(lab, ck)
        groups[f] = L.add_cdict(groups.get(f, {}), G.kappa({ck: e}))
tot = {}
def show(name, cd):
    r, mx, nr, ny = L.fit({k: L.bps_part(v, ext) for k, v in cd.items()}, basis, free, syms)
    M = np.array(r).reshape(2, 2) / C2
    print(f"{name:26s} M = [[{L.qround(M[0,0])}, {L.qround(M[0,1])}], [{L.qround(M[1,0])}, {L.qround(M[1,1])}]]   resid {mx:.1e}")
    return M
Ms = {}
for f in sorted(groups):
    Ms[f] = show(f, groups[f]); tot = L.add_cdict(tot, groups[f])
b3 = {}
for f in groups:
    if f.startswith("(b3)"): b3 = L.add_cdict(b3, groups[f])
show("(b3) triangle, both", b3)
show("total", tot)
