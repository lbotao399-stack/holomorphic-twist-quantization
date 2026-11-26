"""Lane W2, operator side (frame Psi): K_1 and M_1 on the scalar bilinears, the K_b position decomposition, and the
ordered two-site density of Q_1 on the su(2) family; master formula
   hbar L_1(O)^(1)(x) = sum_{a<b} (+-) Upsilon_x(X_a, X_b) - {hbar F_1^(1)(x), O}
with the two-body kernels Upsilon_x = [eps^0] of the defect cycles (op_kern.ups on the 56-space of hk2, frame Psi, the K_b
vertex completed by s_{K_b}Psi) and the one-body terms from the action side of lane W2:
   F_1^(1)(K_b)|_2 = -4u (b,x) N o j (+ closed),  {N o j, X} = n_F X (n_F = 2, 4, 1 on A, lam, c)
   => -{F_1^(1)(K_b), X(x_O)} = +4 (b,x_O) n_F(X) X(x_O);   F_1^(1)(M)|_2 = sum_d th^M_d S(M)_d  => -t_M rho_0(M) (uniform t_M);
   F_1^(1)(xi)|_2 = (L - 79/12)(T1+T2) o j + th^xi_V S^V_2 + th^xi_perp S^perp_2."""
import os, json, time, itertools
import numpy as np
import sympy as sp
import hk2 as H
import hk2_ops as HO
OUTW = os.path.join(H.OUTD, 'w2')
C, K, F, OB, T = HO.C, HO.K, HO.F, HO.OB, HO.T
S1 = HO.S1
SB = [np.asarray(m) for m in S1.SB]


def vs(v):
    return C.vstr(v)


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


def K1_bilinears(b=T.B_DIR if hasattr(T, 'B_DIR') else np.array([1, -2, 1, 3]), xOs=((0, 0, 0, 0), (1, -1, 2, 0), (0, 2, -1, 1))):
    """per ordered output word (same, exch, trace, diag) on (A_perp, A_perp) -> (A_perp A_perp): Upsilon_K at x_O and
    Upsilon^0_Delta; K_1(O(x_O)) for O traceless / trace; compared with -(b,x_O) D_1(O) (translation part removed: the
    outputs are taken at total momentum q1 + q2 and the classical K_0 transport is the v(x_O).P part of Upsilon_K, which
    vanishes identically on the defect cycles (Upsilon_P = 0))"""
    out = {}
    D = F.bil_sector(('D0',))
    sD = {k: sp.sympify(vs(v)) for k, v in D.items()}
    D1tl = sD['same'] + sD['exch'] - 2 * 8
    D1tr = sD['same'] + sD['exch'] + 6 * sD['trace'] - 2 * 8
    out['D_1 (traceless, trace) from Upsilon^0_Delta - 16'] = [str(D1tl), str(D1tr)]
    for xO in xOs:
        Ks = F.bil_sector(('Kfull', np.asarray(b, dtype=float), np.asarray(xO, dtype=float)))
        sK = {k: sp.sympify(vs(v)) for k, v in Ks.items()}
        bx = int(np.dot(b, xO))
        ob = 2 * 4 * 2 * bx            # +4 (b,x_O) n_F per A letter, two letters
        K1tl = sp.expand(sK['same'] + sK['exch'] + ob)
        K1tr = sp.expand(sK['same'] + sK['exch'] + 6 * sK['trace'] + ob)
        out['x_O = %s' % (xO,)] = {'Upsilon_K (same, exch, trace, diag)': {k: str(v) for k, v in sK.items()},
                                   'one-body +4(b,x_O) n_F': str(ob), 'K_1 traceless': str(K1tl), 'K_1 trace': str(K1tr),
                                   '-(b,x_O) D_1 traceless': str(sp.expand(-bx * D1tl)), '-(b,x_O) D_1 trace': str(sp.expand(-bx * D1tr)),
                                   'K_1 + (b,x_O) D_1 (traceless, trace)': [str(sp.expand(K1tl + bx * D1tl)), str(sp.expand(K1tr + bx * D1tr))]}
    return out


def su2_Q1_density(xi, w=None, nq=3, seed=7):
    """ordered two-site density of the two-body part of Q_1 on (Z, Z), Z = iota_w A|_perp with w null (complex):
    output words (A_perp, lam) and (lam, A_perp) and the gauge sector (A_V, lam), (c, lam*); fitted per word on the
    classical images: (w.a)(rho(w)xi, l) on the word (Z-slot, psi-slot)."""
    R = C.Rng(seed)
    if w is None:
        w = np.array([1, 1j, 0, 0, 0, 0], dtype=complex)        # (w, w) = 0
    rho = lambda ww: sum(ww[i] * (SB[4 + i] @ xi) for i in range(6))
    Z = ('AW', w, None)
    res = {}
    for word in (('AW', 'lamP'), ('lamP', 'AW'), ('AW', 'lamM'), ('lamM', 'AW')):
        rows = []
        for _ in range(nq):
            legs = [(t, R.vec(t), R.mom()) for t in word]
            v = K.ups(('xi', xi), Z, Z, legs)['fin']
            a = [l for l in legs if l[0] == 'AW'][0][1]; lam = [l for l in legs if l[0] != 'AW'][0][1]
            base = complex(np.dot(w, a) * np.dot(rho(w), lam))
            rows.append((F.symv(v), base))
        ratios = set()
        for sv, base in rows:
            if abs(base) > 1e-12:
                ratios.add(str(sp.nsimplify(sp.expand(sv / F.symc(base)))))
            else:
                ratios.add('base 0, value %s' % sv)
        res['%s-%s' % word] = sorted(ratios)
    return res


def run(log=print):
    HO.setup()
    t0 = time.time()
    res, gates = {}, []
    kb = K1_bilinears()
    res['K_1 on the scalar bilinears'] = kb
    okK = all(v['K_1 + (b,x_O) D_1 (traceless, trace)'] == ['0', '0'] for k, v in kb.items() if k.startswith('x_O'))
    gates.append(gate('G-K1: K_1(O(x_O)) = -(b,x_O) D_1(O) on F0 (traceless and trace, three x_O)',
                      {k: v['K_1 + (b,x_O) D_1 (traceless, trace)'] for k, v in kb.items() if k.startswith('x_O')}, '0', okK,
                      'two-body Upsilon_K (defect cycles with s_K Psi) + one-body 4(b,x_O) n_F from F_1(K_b) = -4u(b,x)N o j'))
    log('  K_1 done %.0f s' % (time.time() - t0))
    res['su(2) Q_1 ordered two-site density (xi in S_+ (x) W)'] = su2_Q1_density(T.XI_P)
    res['su(2) Q_1 ordered two-site density (xibar in S_- (x) W^*)'] = su2_Q1_density(T.XI_M)
    log('  su(2) Q_1 done %.0f s' % (time.time() - t0))
    res['seconds'] = round(time.time() - t0, 1)
    return res, gates


if __name__ == '__main__':
    H.activate('new')
    r, g = run()
    json.dump({'results': r, 'gates': g}, open(os.path.join(OUTW, 'O_ops1.json'), 'w'), indent=1, default=str)
    print(json.dumps({'results': r, 'gates': g}, indent=1, default=str))
