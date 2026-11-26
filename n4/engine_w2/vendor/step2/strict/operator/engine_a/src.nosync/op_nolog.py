"""Engine A (route A), operator side, gate G-noLog (numerical cross-check of the simplex formula on single configurations):
for a defect configuration with E = 2 edges (k_I = 0: the cubic term T5 of S^(1)(xi) on the cycle, special edge adjacent),
the Schwinger integral
   16 pi^2 I(eps) = int_0^eps dt_s int_eps^infty dt_p  T^-2 exp(-Phi(t)) sum_j (Lap^j N)(c(t)) / (j! (4T)^j),
   T = t_s + t_p,  c = -(t_s q_s + t_p q_p)/T,  Phi = sum_e t_e |q_e|^2 - |sum_e t_e q_e|^2 / T,
(N(k) the contracted chain numerator of qa_core / cq_gcore, real Euclidean momenta) is integrated numerically with
mpmath at several eps and fitted to A/eps + B + C log eps + D eps + E eps log eps; A, B are compared with the exact
pole and eps^0 of the simplex formula for the same configuration (GSimplex), C with 0."""
import math
from fractions import Fraction
import numpy as np
import mpmath as mp
import op_common as C, op_tables as T

QC, G, Q = C.QC, C.G, C.Q


def lap_poly(P):
    out = {}
    for e, v in P.items():
        for mu in range(4):
            if e[mu] >= 2:
                e2 = list(e); e2[mu] -= 2; e2 = tuple(e2)
                out[e2] = out.get(e2, 0) + v * e[mu] * (e[mu] - 1)
    return out


def peval(P, k):
    tot = mp.mpc(0)
    for e, v in P.items():
        t = mp.mpc(v.real, v.imag)
        for mu in range(4):
            if e[mu]:
                t *= k[mu] ** e[mu]
        tot += t
    return tot


def configs_E2(Xa, Xb, legs, gen):
    ta, za, fa = Xa; tb, zb, fb = Xb
    for st, blks, P0s, P1s, scale, odd, spos, sig, lines in QC.configs(legs, gen):
        if len(lines) != 2:
            continue
        Kp, qs, P0 = G.chain(blks, P0s, P1s, lines, ta, tb)
        if not Kp:
            continue
        poly = {}
        for e, M in Kp.items():
            if e[4] != 0:
                continue
            v = complex(np.asarray(za) @ M @ np.asarray(zb))
            if abs(v) > 1e-12:
                poly[e[:4]] = v
        if not poly:
            continue
        yield sig, Kp, qs, poly


def numeric(poly, q0, sig, eps):
    qs_ = [np.real(np.asarray(q, dtype=complex)) for q in q0]
    s = sig; p = 1 - sig
    laps = [poly]
    deg = max(sum(e) for e in poly)
    for j in range(1, deg // 2 + 1):
        laps.append(lap_poly(laps[-1]))
    qs_m = [[mp.mpf(float(x)) for x in q] for q in qs_]
    def f(ts, tp):
        t = [None, None]; t[s] = ts; t[p] = tp
        Tt = ts + tp
        sv = [t[0] * qs_m[0][mu] + t[1] * qs_m[1][mu] for mu in range(4)]
        Phi = sum(t[e] * sum(x * x for x in qs_m[e]) for e in range(2)) - sum(x * x for x in sv) / Tt
        c = [-x / Tt for x in sv]
        acc = mp.mpc(0)
        for j, L in enumerate(laps):
            acc += peval(L, c) / (mp.factorial(j) * (4 * Tt) ** j)
        return acc * mp.exp(-Phi) / Tt ** 2
    eps = mp.mpf(eps)
    inner = lambda tp: mp.quad(lambda ts: f(ts, tp), [0, eps])
    return mp.quad(inner, [eps, 10 * eps, 1, mp.inf])


def run(npts=2, seed=11, log=print):
    mp.mp.dps = 30
    gx = QC.odd_gen(T.XI_P)
    R = C.Rng(seed)
    rows = []
    allok = True
    for it in range(npts):
        Xa = ('AW', R.vec('AW'), None); Xb = ('lamP', R.vec('lamP'), None)
        q = R.mom()
        legs = [('AW', R.vec('AW'), q)]
        for sig, Kp, qs, poly in configs_E2(Xa, Xb, legs, gx):
            Sx = G.GSimplex(qs)
            E_ = len(qs[0])
            fin = QC._from_rl(Sx.evaluate(Kp, 'fin', s=sig)[0], E_, Xa[1], Xb[1])
            pole = QC._from_rl(Sx.evaluate(Kp, 'spec', s=sig, m=1)[0], E_, Xa[1], Xb[1])
            finc = sum(complex(float(v[0]), float(v[1])) * (1 if i == 0 else math.log([1, 2, 3, 5, 7][i])) for i, v in enumerate(fin))
            polec = complex(float(pole[0][0]), float(pole[0][1]))
            epss = [mp.mpf(x) for x in ('1e-3', '5e-4', '2e-4', '1e-4', '5e-5', '2e-5', '1e-5')]
            vals = [numeric(poly, qs[0], sig, e) for e in epss]
            # fit A/e + B + C log e + D e + E e log e + F e^2 on six points, check the seventh
            basis = lambda e: [1 / e, 1, mp.log(e), e, e * mp.log(e), e * e]
            Mrows = [basis(e) for e in epss[:6]]
            sol = mp.lu_solve(mp.matrix(Mrows), mp.matrix(vals[:6]))
            A_, B_, C_ = complex(sol[0]), complex(sol[1]), complex(sol[2])
            pred6 = sum(sol[i] * bi for i, bi in enumerate(basis(epss[6])))
            chk6 = abs(complex(pred6 - vals[6])) / max(1e-30, abs(complex(vals[6])))
            ok = abs(C_) < 1e-4 * max(1, abs(B_)) and abs(A_ - polec) < 1e-8 * max(1, abs(polec)) and abs(B_ - finc) < 1e-4 * max(1, abs(finc))
            allok &= ok
            rows.append({'q': [int(x) for x in q], 'special_edge': sig, 'numeric_fit': {'1/eps': str(A_), '1': str(B_), 'log eps': str(C_)},
                         'simplex': {'pole': str(polec), 'eps0': str(finc)}, 'extrapolation check (6th eps)': float(chk6), 'pass': bool(ok)})
            log('  G-noLog numeric: sigma=%d fit A=%s B=%s C=%s | simplex pole=%s eps0=%s | %s' % (sig, A_, B_, C_, polec, finc, ok))
    return rows, allok
