"""Independent check of claim 1 and of the matrix part of claim 3; definitions in mycx.py."""
from mycx import *

RES = {}


def rec(k, v):
    RES[k] = v
    print(k, ':', v, flush=True)


# ------------------------------------------------------------------ momentum space, frame Psi
Q, Qm, G, Gm = QPsi(p), QPsi(neg(p)), QGF(p), QGF(neg(p))
rec('M1 Q^2=0', zero(Q * Q))
rec('M2 (QGF)^2=0', zero(G * G))
rec('M3 H=[Q,QGF]=|p|^2 on all 56 slots', zero(Q * G + G * Q - P2 * sp.eye(N56)))
rec('M4 Q preserves pairing: Q(p)^T Om + Pi Om Q(-p) = 0', zero(Q.T * OM + Pi * OM * Qm))
rec('M5 QGF opposite adjointness: G(p)^T Om - Pi Om G(-p) = 0', zero(G.T * OM - Pi * OM * Gm))
rec('M5neg QGF with the SAME adjointness as Q fails', not zero(G.T * OM + Pi * OM * Gm))
rec('M6 order of QGF <= 1', max(sp.Poly(x, *p).total_degree() for x in G if x != 0) <= 1)
# the free action from Q: 1/2 <A,QA> on A (even) = -1/4 int ((dA,dA)+(d^*A)^2) -> block -1/2|p|^2
iA = r('AV') + r('AW')
blk = (OM * Q)
rec('M7 real slice: <A,QA> block = -1/2|p|^2 * 1_10', zero(sp.Matrix(10, 10, lambda i, j: blk[iA[i], iA[j]]) + P2 / 2 * sp.eye(10)))
# ranks at several random rational momenta
random.seed(2026)
rk = []
for _ in range(4):
    pn = dict(zip(p, [sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for _ in range(4)]))
    if all(v == 0 for v in pn.values()):
        continue
    Qn, Gn = Q.subs(pn), G.subs(pn)
    kerG = Gn.nullspace()
    fields = set(sum([r(s) for s in FIELD_SLOTS], []))
    kerG_is_fields = all(all(v[i] == 0 for i in range(N56) if i not in fields) for v in kerG) and len(kerG) == 28
    rk.append((tuple(pn.values()), Qn.rank(), Gn.rank(), Qn.row_join(Gn).rank(), kerG_is_fields,
               len(Qn.nullspace()) == Qn.rank()))
rec('M8 ranks (p, rkQ, rkQGF, rk[Q|QGF], KerQGF=field slots, KerQ=ImQ)', rk)
# Lemma 6.5.1 on R^4 at p != 0
Pp = G / P2
rec('M9 QP+PQ=1, P^2=0, PQP=P, QPQ=Q',
    zero((Q * Pp + Pp * Q).applyfunc(sp.cancel) - sp.eye(N56)) and zero(Pp * Pp)
    and zero((Pp * Q * Pp - Pp).applyfunc(sp.cancel)) and zero((Q * Pp * Q - Q).applyfunc(sp.cancel)))
# zero modes: cohomology of Q(0)
Q0 = Q.subs({t: 0 for t in p})
rec('M10 p=0: dim H(Q(0)) per colour (54 expected: cbar pair contractible)', N56 - 2 * Q0.rank())
# kernel of the identity and the propagator (P = (QGF x 1)K, first factor momentum p)
K = (Pi * OM.inv()).applyfunc(sp.nsimplify)
rec('M11 K0 = Pi Om^{-1} has -1 on every field/antifield pair (both orders) [lam: -inverse pairing]',
    all(K[k, l] == -1 and K[l, k] == -1 for a, b in [('AV', 'AsV'), ('AW', 'AsW'), ('c', 'cs'), ('cb', 'cbs')] for k, l in zip(r(a), r(b))))
Pk = (G * K).applyfunc(sp.expand)
names = {}
for n in SL:
    for i in r(n):
        names[i] = n
pairs = sorted(set((names[i], names[j]) for i in range(N56) for j in range(N56) if Pk[i, j] != 0))
rec('M12 nonzero slot pairs of P', pairs)
rec('M13 P fibre factors AA, c(x)cbar, cbar(x)c', (Pk[0, 0], Pk[r('c')[0], r('cb')[0]], Pk[r('cb')[0], r('c')[0]]))
Pkm = (Gm * K).applyfunc(sp.expand)
rec('M14 P graded symmetric: P_ij(p) = (-1)^{|i||j|} P_ji(-p)', zero(Pk - sp.Matrix(N56, N56, lambda i, j: (-1) ** (PAR[i] * PAR[j]) * Pkm[j, i])))
rec('M15 P has no antifield leg', all(Pk[i, j] == 0 for i in range(N56) for j in range(N56) if names[i] not in FIELD_SLOTS or names[j] not in FIELD_SLOTS))

# ------------------------------------------------------------------ minimal complex, former operator, chain map j
keep = [i for i in range(N56) if i not in (r('cb')[0], r('cbs')[0])]
prj = sp.zeros(54, N56)
for a, i in enumerate(keep):
    prj[a, i] = 1
iota = prj.T
Qmin = prj * Qmin_on56(p) * iota
Qminm = prj * Qmin_on56(neg(p)) * iota
OMmin = prj * OM * iota
Pimin = prj * Pi * iota
Kmin = (Pimin * OMmin.inv()).applyfunc(sp.nsimplify)


def Gold(q):
    """former Feynman-gauge operator (old Definition c3-qgf), 54 layout via the 56 layout."""
    Gb = sp.zeros(N56, N56)
    for a, b in [('AV', 'AsV'), ('AW', 'AsW')]:
        for k, l in zip(r(a), r(b)):
            Gb[k, l] = -2
    c0, cs0 = r('c')[0], r('cs')[0]
    for m, l in enumerate(r('AV')):
        Gb[c0, l] = I * q[m]                     # A -> -d^*(A|_V) = i iota_q A
    for m, k in enumerate(r('AsV')):
        Gb[k, cs0] = I * q[m]                    # c^* -> d c^*
    rps = rho_p(q, star=True)
    for a, k in enumerate(r('lam')):
        for b, l in enumerate(r('lams')):
            Gb[k, l] = -I * rps[a, b]
    return prj * Gb * iota


Go, Gom = Gold(p), Gold(neg(p))
rec('O1 former: (QGF)^2 != 0', not zero(Go * Go))
pn = dict(zip(p, (sp.Rational(3, 2), -2, 1, sp.Rational(5, 3))))
rec('O2 former ranks at p0 (rkQ, rkG, rk[Q|G], dim)', (Qmin.subs(pn).rank(), Go.subs(pn).rank(), Qmin.subs(pn).row_join(Go.subs(pn)).rank(), 54))
rec('O3 former H=|p|^2', zero(Qmin * Go + Go * Qmin - P2 * sp.eye(54)))
N, Nm = Nmap(p), Nmap(neg(p))
Phi, Phim = sp.eye(N56) + N, sp.eye(N56) + Nm
rec('J0 Phi symplectic: Phi(p)^T Om Phi(-p) = Om', zero(Phi.T * OM * Phim - OM))
j, jm = prj * Phi, prj * Phim
rec('J1 chain map: j Q_Psi = Q_min j', zero(j * Q - Qmin * j))
# push-forward of kernels: (j x j)K = j(p) K j(-p)^T
rec('J2 (j x j)K_0 = K_0^min (directly, not via j j^dag)', zero(j * K * jm.T - Kmin))
Pold = (Go * Kmin).applyfunc(sp.expand)
rec('J3 (j x j)P_Psi = P_former (directly)', zero((j * Pk * jm.T).applyfunc(sp.expand) - Pold))
QC = Qprime(p)
GC = (Phi * G * (sp.eye(N56) - N)).applyfunc(sp.expand)
rec('J4 compression in frame C: pr QGF_C iota = G_former', zero(prj * GC * iota - Go))
rec('J5 frame-Psi naive compression pr QGF iota != G_former (A->c, c*->A*_V missing)', not zero(prj * G * iota - Go))
rec('J6 QGF_C entry cbar -> cbar^* (order 2)', sp.factor(GC[r('cbs')[0], r('cb')[0]]))
pin = sp.zeros(N56, N56)
pin[r('cb')[0], r('cb')[0]] = 1
pin[r('cbs')[0], r('cbs')[0]] = 1
rec('J7 G_former^2 = - pr QGF_C pi_cbar QGF_C iota', zero(Go * Go + prj * GC * pin * GC * iota))
rec('J8 frame C: QGF_C^2=0, [Q_C,QGF_C]=|p|^2', zero(GC * GC) and zero(QC * GC + GC * QC - P2 * sp.eye(N56)))
json.dump({k: str(v) for k, v in RES.items()}, open('item1_momentum.json', 'w'), indent=1)
print('momentum-space part done')
