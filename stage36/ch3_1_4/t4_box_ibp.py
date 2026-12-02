"""Check 4 (Ch3-1 flag on the O(xi^2) Delta_BRST x S_{lambda c'} box on psihat_+^I fhat_B):
the exact box density (sum of the four DB_mix graphs, B_S and B_A parts, both orientations) on the covariant network
i (t_F)^I_K C^F_{BE} (psihat^K at x1, c^E at x2), written in the author's coordinates, and its integration-by-parts
class compared with 1/2 (1 - r1 - r2), with and without its momentum-dependent part.
Author's coordinates = mirror of the definition-faithful ones (r1 -> 1 - r1 - r2), see README."""
import json, pickle
from collections import defaultdict
import sympy as sp
import majmodel as MJ  # noqa
import ntaylor as NT
import ncell as NC
import dpost as DP
import diagrams as DG
NT.HERE = DG.HERE
X, Y = "Psi:P", "f"
data = pickle.load(open(DG.HERE / "out" / "A_Psi-P_f_LP.L_DB_mix.pkl", "rb"))
box = defaultdict(int)
for tag, res in data["per_tag"].items():
    for k, v in DG.densities(dict(data, results={"DB_mix": res})).items():
        box[k] += v
hk = NC.hk_densities(X, Y, ["LP.L"], ["P"])
cov = [k for k in hk if k[2] == "T1" and "'F'" in str(k[0]) and sp.expand(hk[k]) != 0][0]
u = sp.expand(hk[cov])
D = sp.expand(box[cov])
w = sp.expand(D / u)                                   # density in units of the kernel (definition-faithful coords)
th = list(DP.al) + list(DP.be)
w0 = sp.expand(w.subs({s: 0 for s in th}))
r1 = 1 - NC.YC - NC.YW
target = sp.expand(u * r1 / 2)                         # = 1/2 (1 - r1 - r2) in the author's coordinates
mirror = lambda e: sp.factor(sp.expand(DG.to_r(e).subs({DG.R1: 1 - DG.R1 - DG.R2}, simultaneous=True)))
res = {}
for name, dens in (("full box density", D), ("momentum-free part only", sp.expand(u * w0))):
    c1 = NC.canonical({(cov[0], cov[1], "T1"): dens})
    c2 = NC.canonical({(cov[0], cov[1], "T1"): target})
    pieces = set(c1.get(cov[:2], {})) | set(c2.get(cov[:2], {}))
    diff = {str(p): str(sp.factor(sp.expand(c1.get(cov[:2], {}).get(p, 0) - c2.get(cov[:2], {}).get(p, 0)))) for p in pieces}
    diff = {k: v for k, v in diff.items() if v != "0"}
    res[name] = dict(ibp_equal_to_half_one_minus_r1_minus_r2=not diff, differences=diff)
    print(name, ": IBP-equal to 1/2(1-r1-r2):", not diff, diff if diff else "")
dmom = sp.expand(w - w0)
res["box density (author coords), momentum-free part"] = str(mirror(w0))
res["box density (author coords), momentum part"] = str(mirror(dmom))
print("momentum-free part (author coords):", mirror(w0))
print("momentum part (author coords):", mirror(dmom))
# delta = theta1 - theta2 form
d1, d2 = sp.symbols("d1 d2")
dm = sp.expand(dmom.subs({DP.al[0]: DP.be[0] + d1, DP.al[1]: DP.be[1] + d2}, simultaneous=True))
res["momentum part depends only on theta1-theta2"] = not dm.has(*DP.be)
print("momentum part depends only on delta = theta1 - theta2:", not dm.has(*DP.be))
json.dump(res, open("out/t4_box_ibp.json", "w"), indent=1)
