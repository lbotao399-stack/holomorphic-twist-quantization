"""Lane W2: arity one along xi and eta in frame Psi, two legs: (i) pullback of the defect cycles (frame Psi = former gauge
fixing composed with j: equal values on the shared sectors, zero on the cbar^* sectors), (ii) the arity-one equation
Q F1(x) + {F1^(0), S(x)} = Ob1(x) with the pulled-back particular solutions
   F1(xi)  = (L - 79/12)(T1 + T2) o j                                   (+ closed directions)
   F1(eta) = sum_mu x^mu (L - 79/12)(T1 + T2)(rho(e_mu) eta) o j - (3L - 3/2) s0 - 5/2 u0     (+ closed directions)
checked exactly on the engine configurations (canonical data alpha, beta^mu)."""
import os, json, time
from fractions import Fraction
import numpy as np
import hk2 as H
import w2fun as W
import w2dens as D
import w2dfun as DF
import w2sym as WS
import hk2_tasks as T1
import w2_run_eng1 as R1
import w2_run_eng2 as R2_
OUTW = os.path.join(H.OUTD, 'w2')
L = np.log(1.5)
SS = DF.SS


def v5c(raw):
    """5-vector of (re, im) strings -> complex number with log2, log3 as floats (for the float comparison) and exact"""
    vals = [complex(float(Fraction(a)), float(Fraction(b))) for a, b in raw]
    return vals[0] + vals[1] * np.log(2) + vals[2] * np.log(3) + vals[3] * np.log(5) + vals[4] * np.log(7)


def F1_xi(xi):
    T12 = DF.S_xi(xi, ('T1', 'T2'))
    return T12.scale(L - 79 / 12)


def F1_eta(eta):
    eta = np.asarray(eta, dtype=complex)
    F = D.PF()
    for mu in range(4):
        F = F + DF.S_xi(SS[mu] @ eta, ('T1', 'T2')).scale(L - 79 / 12).times_x(mu)
    F = F + DF.s0(eta).scale(-(3 * L - 1.5)) + DF.u0(eta).scale(-2.5)
    return F


def check(tag, F1, Sx, qp, g0, keys=('0', '0b0', '0b1', '0b2', '0b3'), pos=True):
    data = json.load(open(os.path.join(OUTW, tag + '.json')))
    QF = D.Qd(F1, qp)
    B = D.brd(g0, 0, Sx).scale(27 / 16)
    worst, scale, n = 0.0, 0.0, 0
    per = {}
    for key, recs in data.items():
        t1, t2 = key.split('|')
        w = 0.0
        for r in recs:
            u1 = np.array([complex(a, b) for a, b in r['u1']]); u2 = np.array([complex(a, b) for a, b in r['u2']])
            ob = [v5c(r['val'][k]) for k in keys]
            tr = [a + b for a, b in zip(D.canon_vec(QF, t1, u1, t2, u2, r['p'])[:5], D.canon_vec(B, t1, u1, t2, u2, r['p'])[:5])]
            if not pos:
                tr = tr[:1]; ob = ob[:1]
            d = max(abs(x - y) for x, y in zip(ob, tr))
            w = max(w, d); scale = max(scale, max(abs(x) for x in ob)); n += 1
        per[key] = w
        worst = max(worst, w)
    return {'max |Ob1 - (Q F1 + {F1^(0),S})|': worst, 'max |Ob1|': scale, 'configs': n, 'per sector': per}


def pullback(tag):
    """new-mode (frame Psi) versus old-mode values on the shared sectors; cbar^* sectors must vanish in frame Psi"""
    new = json.load(open(os.path.join(OUTW, tag + '.json')))
    old = json.load(open(os.path.join(OUTW, tag + '_old.json')))
    out = {}
    for key in new:
        if key not in old:
            continue
        mx = 0.0; sc = 0.0
        for rn, ro in zip(new[key], old[key]):
            assert rn['u1'] == ro['u1'] and rn['u2'] == ro['u2'] and rn['p'] == ro['p']
            for k in rn['val']:
                a, b = v5c(rn['val'][k]), v5c(ro['val'][k])
                mx = max(mx, abs(a - b)); sc = max(sc, abs(a))
        out[key] = {'max |new - old|': mx, 'max |new|': sc}
    return out


def run(log=print):
    t0 = time.time()
    qp = D.qpoly()
    g0 = D.gpoly(lambda mm: T1.F_dsAdsA(mm), 0)
    res = {}
    for tag, xi in (('ob1xiP', R1.XI['P1']), ('ob1xiM', R1.XI['M1'])):
        res[tag] = check(tag, F1_xi(xi), DF.S_xi(xi), qp, g0, keys=('0',), pos=False)
        log('  %s %s' % (tag, res[tag]['max |Ob1 - (Q F1 + {F1^(0),S})|']))
    for tag, eta in (('ob1etaP', R2_.ETA['P1']), ('ob1etaM', R2_.ETA['M1'])):
        res[tag] = check(tag, F1_eta(eta), DF.S_eta(eta), qp, g0)
        log('  %s %s' % (tag, res[tag]['max |Ob1 - (Q F1 + {F1^(0),S})|']))
    for tag in ('ob1xiP', 'ob1etaP'):
        res['pullback ' + tag] = pullback(tag)
    res['seconds'] = round(time.time() - t0, 1)
    return res


if __name__ == '__main__':
    H.activate('new')
    r = run()
    json.dump(r, open(os.path.join(OUTW, 'A_ar1_gates.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
