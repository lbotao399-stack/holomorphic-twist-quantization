#!/usr/bin/env python3
"""Second (analytic) route for P4 = Y_Ld -> V -> ghost-gluon (external c) -> c'c line -> g C c lam lam^dd -> lam -> Y_Ld.
At zero external momenta every line carries k; int k^P k^R/k^6 -> g^{PR} N_loop/4, so the loop turns the V index M of
Y_Ld = lam^dd_A K^M (nabla_M lam)^A into the gamma_M of the gaugino line:
    P4 = const * C^{A1}_{BC} C^F_{BE} C^{A2}_{FC} c^E * lam^dd_{A1}^T  O C_low  lam^dd_{A2},   O := sum_M K^M gamma_M,
    K^M = g^M g^N xi xibar g_N - xi xibar g^M + g5 xi xibar g5 g^M + (xibar g^M xi) 1      (d-dimensional M, N).
Checks (exact; xi_1, xi_2 kept distinct, then symmetrized; hat words by the metric-part rule, legs along u):
  (a) O|_{n^0} = 0 (4d Fierz);  (b) O C_low|_{n^1} = n (g5 xi)(g5 xi)^T, a SYMMETRIC matrix;
  (c) the colour factor is totally antisymmetric (= +C2/2 eps^{A1 E A2} for su(2)), lam^dd commuting
      => lam^dd_{A1}^T S lam^dd_{A2} C^{A1 E A2} = 0 for symmetric S.  Hence Fin P4 = 0."""
import itertools
from fractions import Fraction as Fr
import numpy as np
import engine38 as E
from calib_m5_m6 import sym_xi

GAM, G5, CUP, CLOW, ONE4 = E.GAM, E.G5, E.CUP, E.CLOW, E.ONE4
F, C2 = E.structure_constants("su2")


def evaluate(terms):
    """terms: list of (coef, chain1, chain2, kind). chain = list of letters: ('G',label) | ('g5',) | ('XI',) marks the
    xi slot.  kind 'outer': O = [chain1 xi1][xi2^T CUP chain2]  (chain1 left of xi1, chain2 right of xi2bar)
    kind 'scalar': O = (xi1^T CUP chain1 xi2) * chain2 .  Returns {npow: array [A, B, x1, x2]} of O (4x4 operator)."""
    out = {}
    for coef, ch1, ch2, kind in terms:
        labels = sorted({f[1] for f in ch1 + ch2 if f[0] == "G"})
        for hs in itertools.product([False, True], repeat=len(labels)):
            ishat = dict(zip(labels, hs))
            bar = [l for l in labels if not ishat[l]]
            nid = itertools.count()
            words, occ = [], {}
            for ch in (ch1, ch2):
                w = []
                for f in ch:
                    if f[0] == "G" and ishat[f[1]]:
                        x = next(nid)
                        w.append(x)
                        occ.setdefault(f[1], []).append(x)
                words.append(w)
            H = E.hat_value(words, [tuple(v) for v in occ.values()], [])
            if not H:
                continue
            arr = E.zeros((4, 4, 4, 4))
            for vals in itertools.product(range(4), repeat=len(bar)):
                env = dict(zip(bar, vals))

                def mat(ch):
                    M = ONE4
                    for f in ch:
                        M = E.mm(M, G5 if (f[0] == "g5" or ishat[f[1]]) else GAM[env[f[1]]])
                    return M
                M1, M2 = mat(ch1), mat(ch2)
                if kind == "outer":     # O_{A B} = (M1)_{A x1} (CUP M2)_{x2 B}
                    t = np.einsum("ax,yb->abxy", M1, E.mm(CUP, M2))
                else:                   # O_{A B} = (CUP M1)_{x1 x2} (M2)_{A B}
                    t = np.einsum("xy,ab->abxy", E.mm(CUP, M1), M2)
                arr = arr + t
            for k, v in H.items():
                add = arr * E.GQ(Fr(coef) * v)
                out[k] = out[k] + add if k in out else add
    return out


G = lambda l: ("G", l)
terms = [(1, [G("M"), G("N")], [G("N"), G("M")], "outer"),          # g^M g^N xi xibar g_N g_M
         (-1, [], [G("M"), G("M")], "outer"),                      # - xi xibar g^M g_M
         (1, [("g5",)], [("g5",), G("M"), G("M")], "outer"),       # g5 xi xibar g5 g^M g_M
         (1, [G("M")], [G("M")], "scalar")]                        # (xibar g^M xi) g_M
O = evaluate(terms)
Os = {k: sym_xi(v, [2, 3]) for k, v in O.items()}
print("O n-powers:", sorted(O))
print("(a) O|n^0 xi-symmetrized = 0:", E.is_zero(Os.get(0, E.zeros((4, 4, 4, 4)))))
OC1 = np.einsum("abxy,bc->acxy", Os[1], CLOW)
target = sym_xi(np.einsum("ax,cy->acxy", G5, G5), [2, 3])
print("(b) O C_low|n^1 = n (g5 xi)(g5 xi)^T:", E.is_zero(OC1 - target),
      "| symmetric in the two lam^dd indices:", E.is_zero(OC1 - np.transpose(OC1, (1, 0, 2, 3))))
print("    other n-powers:", {k: E.is_zero(v) for k, v in Os.items() if k > 1})
col = np.zeros((3, 3, 3), dtype=object)
for A1, Ee, A2 in itertools.product(range(3), repeat=3):
    col[A1, Ee, A2] = sum(F[A1, B, Cc] * F[Fx, B, Ee] * F[A2, Fx, Cc] for B in range(3) for Cc in range(3) for Fx in range(3))
anti = all(col[a, e, b] == -col[b, e, a] for a, e, b in itertools.product(range(3), repeat=3))
prop = all(col[a, e, b] == Fr(C2, 2) * F[a, e, b] for a, e, b in itertools.product(range(3), repeat=3))
print("(c) ring colour C^{A1}_{BC} C^F_{BE} C^{A2}_{FC} antisymmetric in (A1, A2):", anti, "| = +C2/2 C^{A1 E A2}:", prop)
