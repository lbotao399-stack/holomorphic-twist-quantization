"""Lane W2 session 2, item (a), operator side: [K,P] = D + M at order hbar on the F0 descendants.
For a primary O_T(x) (scalar bilinear) K_1(O_T(x)) = -(b,x) D_1(O_T) O_T(x) (session 1, three x_O), P_1 = 0 (t_P = 0) and
M_1 = 0; then L o L = 0 along (K_b, P_b') at order hbar (arity-two operator kernels along P vanish: s_P Psi = 0, translations
commute with K_eps, P(eps,T), I) is equivalent to
    K_1(d_{b'} O_T)(0) = -(b,b') D_1(O_T) O_T(0)   (P_0 acts on the fields only; the tree relation K_0(d_{b'}O)(0) = -(b,b') D_0 O(0)
    follows from v_K(0) = d v_K(0) = 0 and the weight term); one-body -{F_1^(1)(K_b), d_{b'} X}(0) = +4 (b,b') n_F X.
Two-body: Upsilon^0_{K_b} (defect cycles at x_O = 0, Taylor data of v_K, s_K Psi) on the words (d_{b'} A_I, A_J) and (A_I, d_{b'} A_J)
(derivative letters: op_common.deriv_poly), outputs (A_c, A_c) projected on T (diagonal T)."""
import os, json, time
import numpy as np
import sympy as sp
import hk2 as H
H.activate('new')
import hk2_ops as HO
import hk2_konishi as HK
C, K, F, T = HO.C, HO.K, HO.F, HO.T
OUTW = os.path.join(H.OUTD, 'w2')


def D1_bilinears():
    """D_1 on O_T from the engine (task TO1 route): sum Upsilon^0_Delta (same, exch, trace) + one-body -(2 x 4 n_F(A)) at theta = 0"""
    Dd = {k: sp.sympify(HO.vs(v)) for k, v in F.bil_sector(('D0',)).items()}
    ob = -(2 * HO.NEW_PHI['A'])
    return {'20prime': sp.expand(Dd['same'] + Dd['exch'] + ob), 'K': sp.expand(Dd['same'] + Dd['exch'] + 6 * Dd['trace'] + ob)}


def run(b=np.array([1., -2, 1, 3]), bp=np.array([2., 1, -1, 1]), log=print, reuse=None):
    """reuse: path of an earlier output of THIS script; its two-body entries (computed by this script) are taken instead of
    recomputing the K_b rings; target and pass are always computed here"""
    HO.setup()
    t0 = time.time()
    old = json.load(open(reuse)) if reuse else None
    D1 = D1_bilinears()
    bb = sp.nsimplify(float(b @ bp))
    fd = C.deriv_poly([bp])
    q1, q2 = np.array([1, 0, 2, -1]), np.array([0, 1, -1, 1])
    Ts = {'K': np.eye(6, dtype=complex), '20prime': np.diag([1, -1, 0, 0, 0, 0]).astype(complex)}
    out = {'b': b.tolist(), "b'": bp.tolist(), '(b,bprime)': float(b @ bp)}
    for tn, Tm in Ts.items():
        words = []
        for I in range(6):
            for J in range(6):
                if Tm[I, J] == 0:
                    continue
                words.append((Tm[I, J], ('AW', HK.e6(I), fd), ('AW', HK.e6(J), None)))
                words.append((Tm[I, J], ('AW', HK.e6(I), None), ('AW', HK.e6(J), fd)))
        if old is not None:
            twob = sp.sympify(old[tn]['two-body sum Upsilon^0_K on d_{bprime} O_T (projection on O_T)'])
            log('   %s: two-body taken from %s (rings not recomputed)' % (tn, reuse))
        else:
            twob = twobody(Tm, words, b, q1, q2, tn, t0, log)
        oneb = 4 * bb * 4
        K1 = sp.expand(twob + oneb)
        target = sp.expand(-bb * D1[tn])
        out[tn] = {'two-body sum Upsilon^0_K on d_{bprime} O_T (projection on O_T)': str(sp.expand(twob)),
                   'one-body +4 (b,bprime) n_F (two A letters, both placements)': str(oneb),
                   'K_1(d_{bprime} O_T)(0) = two-body + one-body': str(K1),
                   'D_1(O_T) (engine, sum Upsilon^0_Delta - 4 n_F, theta = 0)': str(D1[tn]),
                   'target -(b,bprime) D_1(O_T)': str(target),
                   'pass': bool(sp.simplify(K1 - target) == 0)}
        if old is not None:
            out[tn]['two-body source'] = 'earlier run of this script (%s)' % os.path.basename(reuse)
        log('   %s: %s' % (tn, out[tn]))
    out['seconds'] = round(time.time() - t0, 1)
    return out


def twobody(Tm, words, b, q1, q2, tn, t0, log):
        num = C.vzero()
        for c in range(6):
            if Tm[c, c] == 0:
                continue
            legs = [('AW', HK.e6(c), q1), ('AW', HK.e6(c), q2)]
            acc = C.vzero()
            for coef, Xa, Xb in words:
                v = K.ups(('K0', b), Xa, Xb, legs)['fin']
                acc = C.vadd(acc, C.vscale(v, C.g(coef)))
            num = C.vadd(num, C.vscale(acc, C.g(Tm[c, c])))
            log('   %s c=%d done (%.0f s)' % (tn, c, time.time() - t0))
        # the output O_T is evaluated on legs at q1, q2: the projection is the coefficient of the word basis A_c A_c; the
        # classical d_{b'} acts on the outputs as i b'.(q1 + q2): the descendant's K_1 output is a weight-2 operator (no derivative)
        return F.symv(C.vdiv(num, complex(np.trace(Tm @ Tm))))


if __name__ == '__main__':
    import sys
    reuse = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == '--reuse' else None
    r = run(reuse=reuse)
    json.dump(r, open(os.path.join(OUTW, 'O_KPops.json'), 'w'), indent=1, default=str)
    print(json.dumps(r, indent=1, default=str))
