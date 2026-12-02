import json, numpy as np, sympy as sp, warnings
warnings.filterwarnings("ignore")
import lib36 as L, ops36 as O
import ana_glue as G
ext3 = G.ext3; free=["C","D","E"]; syms = L.syms_for(ext3)
sample = L.colour_sample(3, 400)
mi = {}
basis = G.mes(ext3)
vs = [L.vectorize(b, free, sample, syms, mi) for _, b in basis]
diag = []
for lab, ent in G.d["g3_LVV"].items():
    cd = G.kappa(L.to_cdict(ent))
    if cd: diag.append((lab, L.vectorize(cd, free, sample, syms, mi)))
tot,_ = G.channel_total("g3_LVV", ext3); tv = L.vectorize(tot, free, sample, syms, mi)
ns=len(sample); nm=len(mi)
def flat(v):
    y=np.zeros(nm*ns,dtype=complex)
    for m,x in v.items(): y[mi[m]*ns:(mi[m]+1)*ns]=x
    return y
A=np.array([flat(v) for v in vs]).T
D=np.array([flat(v) for _,v in diag]).T
print("ndiag", D.shape[1], "rank diagrams", np.linalg.matrix_rank(D, tol=1e-8), "rank T", np.linalg.matrix_rank(A,tol=1e-8), "rank [T|D]", np.linalg.matrix_rank(np.hstack([A,D]),tol=1e-8))
y=flat(tv)
for beta in [0.25, 0.75]:
    print("beta",beta,"resid", np.abs(y-A@np.array([6,2,-1,beta])).max())
# full generic space: SU(2)-dotted invariant monomials with F_CDE colour
