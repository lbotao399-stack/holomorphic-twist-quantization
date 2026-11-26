"""Engine A (route A), operator side, task OP4 / gate G-pos: the position decompositions of Thm thm:op-b (i), graph by
graph (configuration sums over the same enumeration), at a point x_O != 0 of the density:
   Upsilon_Delta(x_O)  = 2 x_O^mu Upsilon_{P_mu} + Upsilon^0_Delta
   Upsilon_M(x_O)      = (Om x_O)^mu Upsilon_{P_mu} + Upsilon^0_M
   Upsilon_eta(x_O)    = x_O^mu Upsilon_{rho(e_mu) eta} + Upsilon^0_eta
   Upsilon_{K_b}(x_O)  = v(x_O)^mu Upsilon_{P_mu} - (b,x_O) Upsilon^0_Delta + Upsilon^0_{M_{omega_xO}} + Upsilon^0_{K_b},
                         (omega_xO)_{mn} = 2 (b_m x_O,n - x_O,m b_n)  [v = omega z: (omega_xO z)^m = 2((x_O,z) b^m - (b,z) x_O^m)].
Left sides: the vertex S^(1)(x) at x = x_O + z built directly from the Killing data at x_O (Taylor coefficients of
v(x), its rotation part (antisymmetric part of d_m v_n) and div v at x_O, computed from the field v(x) itself; for eta
the spinor rho(x_O) eta as ONE generator), z^mu -> -i d/dr_mu.  Right sides: the generators built separately (P_mu
with a = e_mu; Delta^0 with dv = 8, a = 2z; M^0 with om = Om^T, a = Om z; K^0 with the Taylor data at 0).  For K_b the
identity tests the decomposition of the Killing data (the linear part of v at x_O is -(b,x_O) times the dilatation field
plus a rotation, with the divergence and spin terms) together with the om / dv conventions of the M and Delta vertices."""
import numpy as np
from fractions import Fraction
import op_common as C, op_kern as K, op_tables as T

S1 = C.S1


def eta_full(eta, xO, Xa, Xb, legs):
    eta = np.asarray(eta, complex)
    xi0 = sum(xO[mu] * (S1.SS[mu] @ eta) for mu in range(4))
    tot = K.ups(('xi', xi0), Xa, Xb, legs)['fin'] if np.any(xi0) else C.vzero()
    return C.vadd(tot, K.ups(('eta0', eta), Xa, Xb, legs)['fin'])


def run(samples, xO=np.array([1, -1, 2, 0]), log=print):
    b = T.B_DIR
    Om = T.OMEGA
    out = []
    allok = {'Delta': True, 'M': True, 'eta': True, 'K': True}
    for (pair, n, ls, seed) in samples:
        R = C.Rng(seed)
        ta, tb = pair.split('|')
        types = [] if ls == '(none)' else ls.split()
        fa, fb = C.letter_derivs(n)
        Xa = (ta, R.vec(ta), fa); Xb = (tb, R.vec(tb), fb)
        legs = [(t, R.vec(t), R.mom()) for t in types]
        P = [K.ups(('P', np.eye(4, dtype=int)[mu]), Xa, Xb, legs)['fin'] for mu in range(4)]
        D0 = K.ups(('D0',), Xa, Xb, legs)['fin']
        row = {'pair': pair, 'n': n, 'leg_set': ls}
        # Delta
        lhs = K.ups(('Dfull', xO), Xa, Xb, legs)['fin']
        rhs = D0
        for mu in range(4):
            rhs = C.vadd(rhs, C.vscale(P[mu], (Fraction(int(2 * xO[mu])), Fraction(0))))
        row['Delta'] = C.veq(lhs, rhs); allok['Delta'] &= row['Delta']
        # M
        lhs = K.ups(('Mfull', Om, xO), Xa, Xb, legs)['fin']
        rhs = K.ups(('M0', Om), Xa, Xb, legs)['fin']
        Ox = Om @ xO
        for mu in range(4):
            rhs = C.vadd(rhs, C.vscale(P[mu], (Fraction(int(round(Ox[mu]))), Fraction(0))))
        row['M'] = C.veq(lhs, rhs); allok['M'] &= row['M']
        # eta (only odd pairs make sense for eta; evaluate anyway)
        eta = T.ETA_P
        lhs = eta_full(eta, xO, Xa, Xb, legs)
        rhs = K.ups(('eta0', eta), Xa, Xb, legs)['fin']
        for mu in range(4):
            if xO[mu]:
                rhs = C.vadd(rhs, C.vscale(K.ups(('etapos', eta, mu), Xa, Xb, legs)['fin'], (Fraction(int(xO[mu])), Fraction(0))))
        row['eta'] = C.veq(lhs, rhs); allok['eta'] &= row['eta']
        # K_b
        dm = 6
        lhs = K.ups(('Kfull', b, xO), Xa, Xb, legs, dmax=dm)['fin']
        vx = np.dot(xO, xO) * b - 2 * np.dot(b, xO) * xO
        omx = np.zeros((4, 4))
        for m in range(4):
            for nn in range(4):
                omx[m, nn] = 2 * (b[m] * xO[nn] - xO[m] * b[nn])
        rhs = C.vscale(D0, (Fraction(-int(np.dot(b, xO))), Fraction(0)))
        for mu in range(4):
            rhs = C.vadd(rhs, C.vscale(P[mu], (Fraction(int(round(vx[mu]))), Fraction(0))))
        rhs = C.vadd(rhs, K.ups(('M0', omx), Xa, Xb, legs)['fin'])
        rhs = C.vadd(rhs, K.ups(('K0', b), Xa, Xb, legs, dmax=dm)['fin'])
        row['K'] = C.veq(lhs, rhs); allok['K'] &= row['K']
        row['K_lhs'] = C.vstr(lhs); row['K_rhs'] = C.vstr(rhs)
        row['K_nonzero'] = not C.viszero(lhs)
        out.append(row)
        log('  G-pos %s n=%d %s: %s' % (pair, n, ls, {k: row[k] for k in ('Delta', 'M', 'eta', 'K')}))
    return out, allok
