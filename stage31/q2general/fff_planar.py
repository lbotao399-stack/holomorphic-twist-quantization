"""Stage 31 / q2general: planar coefficient of Q_2 on the open product (fhat fhat fhat)_ij (general chain, gl(N),
orthonormal Hermitian basis; convention chain.CONVENTION).  The N^2 coefficient, in units (N/16 pi^2)^2 g^3, is the
per-face class of eq:bmhv-s2.  C111 result: (c fhat) -i/6, (fhat c) +i/6 in the Hermitian basis, i.e.
+(1/6)[(dd c)(dd fhat) - (dd fhat)(dd c)] in the anti-Hermitian basis T_A = i t_A of appendix_b (letters X = X^A T_A:
fhat^3 -> -i fhat_H^3 and c_H fhat_H = -c fhat).  preC111: opposite sign.  Usage: python3 fff_planar.py"""
import sys, itertools
import numpy as np
sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else ".")
import theories as TH, chain as CH, planar_check as PC
g = 1.0
res = {}
for N in (3, 4, 5, 6):
    th = TH.gl_adjoint_trace_theory(N, ybar=0.0)
    T = th["T"]; pE, pEp = PC.probes(T, N)
    S = CH.build_S(th, g)
    O = PC.open_product_components(T, 3)
    tot = {"cf": 0.0, "fc": 0.0}
    for sig in itertools.permutations(range(3)):
        w = ("b", "b", "b")
        Os = O.transpose(np.argsort(sig))  # chain position k <-> word position sig[k]
        r = PC.chain_contract(w, S, CH.M_EXACT, Os, pE, pEp)
        for (E, Ep), (al, alp) in r.items():
            # physical rescaling: inputs fhat = SCALE[b] b (three of them), outputs divided by SCALE[E] SCALE[E']
            fac = CH.SCALE["b"] ** 3 / (CH.SCALE[E] * CH.SCALE[Ep])
            al, alp = fac * al, fac * alp
            if (E, Ep) == ("c", "b"):
                tot["cf"] += al; tot["fc"] += alp
            elif (E, Ep) == ("b", "c"):
                tot["fc"] += al; tot["cf"] += alp
            elif abs(al) + abs(alp) > 1e-12:
                print("other output", E, Ep, al, alp)
    # Q_2 = (32 pi^2)^-2 * 1/2 * sum_sigma * vol(R_2)=1/24 ; in units (N/16 pi^2)^2:  factor 1/(4*2*24) / N^2
    res[N] = {k: v / (4 * 2 * 24) / N**2 for k, v in tot.items()}
    print(N, {k: complex(np.round(v, 12)) for k, v in res[N].items()})
Ns = sorted(res)
for k in ("cf", "fc"):
    y = np.array([res[N][k] * N**2 for N in Ns])
    A = np.array([[N**2, N, 1.0] for N in Ns])
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    print(k, "N^2, N, 1 coefficients:", np.round(c, 10), "fit residual", np.abs(A @ c - y).max())
