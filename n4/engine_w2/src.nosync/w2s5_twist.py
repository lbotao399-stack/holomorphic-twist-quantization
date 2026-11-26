"""Lane W2 session 5, item (c): the twisted Q_1 class in frame Psi (valid gauge fixing) on the BK pair channels at zero
displacement and at the first displacement jet, arities 0, 1, 2 included (step2/next/twist/src.nosync imported read-only through
hk2_twist._imp() after hk2.activate('new'); kernels with the c(x)cbar lines, the -([A,c],d cbar) vertex, the lambda-cbar vertex of
S^(1)_Psi(xi), square-zero xi: u_12 = 0).
Output letters normalised as derivative letters directly: the class of d_{a_1}..d_{a_r} X is projected with the explicit closed target
(2i)^r y_{-a_1}..y_{-a_r} X (derivative along n_a <-> 2 i y_{-a}, sector.py), so zero-jet and first-jet entries share one normalisation.
Inputs: X(z) Y(w) with one holomorphic derivative d_k (k = D1, D2) on X or on Y (letters (coef, zeta, deriv, type), deriv a polynomial in
p with d_mu <-> i p_mu).
BK (3.9)-(3.10), (3.13), (3.16): Q_1(X^A(z) Y^B(w)) = f f D_{w,z}(U^D, V^E); to first order in the shifts
   z^k: (1/3) d_k dU dV + (1/6) dU d_k dV,   w^k: (1/6) d_k dU dV + (1/3) dU d_k dV   (zero jet: (1/2) dU dV),
i.e. the derivative of the input X goes to the output attached to X with weight 2/3 and to the other with weight 1/3.
usage: python3 w2s5_twist.py [zero|jet|all]"""
import os, sys, json, time
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_twist as HT
OUTW = os.path.join(H.OUTD, 'w2')
D = HT._imp()
S = D.S
T = S.T
CI_C = [i for i, c in enumerate(S.COMPS) if c[0] == 'c'][0]
NEG = lambda d: tuple(-x for x in d)


def pmul(f, g):
    out = {}
    for e1, c1 in f.items():
        for e2, c2 in g.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            out[e] = out.get(e, 0) + c1 * c2
    return {e: c for e, c in out.items() if abs(c) > 1e-14}


def dpoly(dlist):
    f = {(0, 0, 0, 0): 1.0 + 0j}
    for d in dlist:
        n = S.NV[d]
        g = {}
        for mu in range(4):
            if abs(n[mu]) > 1e-14:
                e = [0, 0, 0, 0]; e[mu] = 1
                g[tuple(e)] = 1j * n[mu]
        f = pmul(f, g)
    return f


def with_d(L, dlist):
    out = []
    for (c, z, f, lt) in L:
        f0 = f if f is not None else {(0, 0, 0, 0): 1.0 + 0j}
        out.append((c, z, pmul(f0, dpoly(dlist)) if dlist else f, lt))
    return out


def sec_c(dlist):
    """output d_{a_1}..d_{a_r} c with the explicit target (2i)^r y_{-a_1}..y_{-a_r} c"""
    chi = S.wt5()
    for d in dlist:
        chi = D.vsum(chi, S.wt5(d))
    m = tuple(sorted((NEG(d) for d in dlist), key=S.YV.index))        # the order of sector.monomials (YV order)
    tgt = {S.name((CI_C, m)): sp.Integer(2) ** len(dlist) * sp.I ** len(dlist)}
    return (chi, 1 + 2 * len(dlist), tgt)


def run_spec(nm, La, Lb, secU, secV, log=print):
    t0 = time.time()
    r = D.assemble3(La, Lb, secU, secV, log=lambda s: None)
    parts = {}
    for k_, v in r['parts'].items():
        ar = k_.split(':')[0]
        parts.setdefault(ar, [0, 0])
        parts[ar][0] += v[0] * v[1]; parts[ar][1] += v[0] * v[2]
    out = {'UX': str(r['UX']), 'VX': str(r['VX']), 'by arity (UX, VX)': {a: [str(sp.nsimplify(sp.expand(x))) for x in p] for a, p in parts.items()},
           'time_s': round(time.time() - t0, 1)}
    log('   %s: UX = %s VX = %s  arities %s (%.1fs)' % (nm, out['UX'], out['VX'], out['by arity (UX, VX)'], out['time_s']))
    return out


def specs_zero():
    sp_ = []
    for (dU, dV) in ((D.D1, D.D2), (D.D2, D.D1)):
        tag = 'd1d2' if dU == D.D1 else 'd2d1'
        sp_.append(('bc_' + tag, D.L_b(), D.L_c(), sec_c([dU]), sec_c([dV])))
        sp_.append(('betagamma00_' + tag, D.L_beta(0), D.L_gamma(0), sec_c([dU]), sec_c([dV])))
    return sp_


def specs_jet():
    """first jet of the bc and beta gamma (Konishi) channels: d_k on X or on Y; outputs with the extra d_k on U or on V"""
    sp_ = []
    for k, kt in ((D.D1, 'k1'), (D.D2, 'k2')):
        for (dU, dV) in ((D.D1, D.D2), (D.D2, D.D1)):
            tag = 'd1d2' if dU == D.D1 else 'd2d1'
            for ch, LX, LY in (('bc', D.L_b(), D.L_c()), ('betagamma00', D.L_beta(0), D.L_gamma(0))):
                for on, LXd, LYd in (('X', with_d(LX, [k]), LY), ('Y', LX, with_d(LY, [k]))):
                    sp_.append(('%s_d%s_%s_%s_outU' % (ch, on, kt, tag), LXd, LYd, sec_c([dU, k]), sec_c([dV])))
                    sp_.append(('%s_d%s_%s_%s_outV' % (ch, on, kt, tag), LXd, LYd, sec_c([dU]), sec_c([dV, k])))
    return sp_


def main(which, log=print):
    fn = os.path.join(OUTW, 'S5_twist_entries.json')
    done = json.load(open(fn)) if os.path.exists(fn) else {}
    todo = (specs_zero() if which in ('zero', 'all') else []) + (specs_jet() if which in ('jet', 'all') else [])
    for nm, La, Lb, sU, sV in todo:
        if nm in done:
            continue
        done[nm] = run_spec(nm, La, Lb, sU, sV, log)
        json.dump(done, open(fn, 'w'), indent=1, default=str)
    return done


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'zero')
