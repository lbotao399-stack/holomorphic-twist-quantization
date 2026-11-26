"""Lane W2 session 4, item (d): the su(1|1) entries Q_1 (Z psi -> psi psi), (psi Z -> psi psi): what the two-leg (chain-ordered)
evaluation returns.  For the pair (X_a, X_b) and ordered output legs the defect chain X_a - Y_1 - Y_2 - X_b carries the colour word
ad_{Y_2} ad_{Y_1} (qa_core); its planar image is +(N/2) T^{y1} T^{y2}, so the chain order of the legs is the planar order.
Here: the value on the output legs (psi(q1), psi(q2)) and (psi(q2), psi(q1)), both input orders, and the bilinear form in the output
letter vectors (on-shell legs u(q), basis lamP vectors) to see whether the psi psi component is the antisymmetric part."""
import json, os, time
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
import w2_su11QS as SQ
K, F = HO.K, HO.F
S11 = SQ.S11
OUT = os.path.join(H.OUTD, 'w2')
HO.setup()
t0 = time.time()
xi, eta, gxx = SQ.find_xi_eta()
good = [q for q in S11.NULLS if abs(S11.lol('psi', q)) > 1e-9]
q1, q2 = good[0], good[1]
gk = ('xi', xi)
res = {}
def val(Xa, Xb, legs):
    return F.symv(K.ups(gk, Xa, Xb, legs)['fin'])
for (X, Y) in (('Z', 'psi'), ('psi', 'Z')):
    v12 = val(S11.LET[X], S11.LET[Y], [S11.leg('psi', q1), S11.leg('psi', q2)])
    v21 = val(S11.LET[X], S11.LET[Y], [S11.leg('psi', q2), S11.leg('psi', q1)])
    n = F.symc(S11.lol('psi', q1) * S11.lol('psi', q2))
    res['%s%s -> psi(q1) psi(q2)' % (X, Y)] = str(sp.nsimplify(v12 / n))
    res['%s%s -> psi(q2) psi(q1)' % (X, Y)] = str(sp.nsimplify(v21 / n))
    print(res, '%.0f s' % (time.time() - t0), flush=True)
# bilinear form in the output letter vectors (off the psi direction): legs ('lamP', e_a, q1), ('lamP', e_b, q2), basis of lamP
B = [np.asarray(v, dtype=complex) for v in H.E.BASIS['lamP']]
M = sp.zeros(len(B), len(B))
for a in range(len(B)):
    for b in range(len(B)):
        M[a, b] = val(S11.LET['Z'], S11.LET['psi'], [('lamP', B[a], q1), ('lamP', B[b], q2)])
res['bilinear form (Z psi -> lamP(q1) lamP(q2)), basis lamP: rank'] = int(M.rank())
P = np.asarray(S11.PSI, dtype=complex)
res['psi coefficients in the lamP basis'] = str(np.round(np.linalg.lstsq(np.column_stack(B), P, rcond=None)[0], 6).tolist())
res['matrix'] = [[str(sp.nsimplify(x)) for x in row] for row in M.tolist()]
res['seconds'] = round(time.time() - t0, 1)
print(json.dumps(res, indent=1), flush=True)
json.dump(res, open(os.path.join(OUT, 't_w2s4_su11pp.json'), 'w'), indent=1)
