import json, numpy as np, sympy as sp
import lib36 as L, ops36 as O
import ana_glue as G
ext3 = G.ext3; free=["C","D","E"]; syms = L.syms_for(ext3)
basis = G.mes(ext3)
tot,_ = G.channel_total("g3_LVV", ext3)
sample = L.colour_sample(3, 400)
mi = {}
vs = [L.vectorize(b, free, sample, syms, mi) for _, b in basis]
tv = L.vectorize(tot, free, sample, syms, mi)
ns=len(sample); nm=len(mi)
def flat(v):
    y=np.zeros(nm*ns,dtype=complex)
    for m,x in v.items(): y[mi[m]*ns:(mi[m]+1)*ns]=x
    return y
A=np.array([flat(v) for v in vs]).T; y=flat(tv)
print("rank", np.linalg.matrix_rank(A, tol=1e-8), "of", A.shape[1])
u,s,vh=np.linalg.svd(A, full_matrices=False); print("sing", s)
print("null", vh[-1]/vh[-1][0])
pred=G.PRED
print("residual with prediction", np.abs(y-A@pred).max(), "norm y", np.linalg.norm(y))
for k in range(4):
    p=pred.copy(); p[k]+=0.1
    print("perturb",k, np.abs(y-A@p).max())
