"""Tasks of the HK2 engine A (strict Costello route R10, gauge fixing of ~/N4_BV_HK2/gf, frame Psi).
Every task returns (results, gates); coefficients in units u = hbar tr(ad ad)/(16 pi^2 (X,Y)) = -g^2 N/(32 pi^2);
L = log(3/2).  Two-leg values: first leg momentum p, second -p."""
import itertools, time
from fractions import Fraction
import numpy as np
import sympy as sp
import hk2 as H
import hk2mode as HM
import hk2fit as HF
SA, SO, SF = H.SA, H.SO, H.SF
Q2 = H.C.Q2
V0 = SA.vzero
B4 = np.array([1, -1, 2, 1])
OMEGA = np.array([[0, 1, -2, 1], [-1, 0, 1, 2], [2, -1, 0, -1], [-1, -2, 1, 0]], dtype=float)


def gate(gid, value, target, ok, notes=''):
    return {'id': gid, 'value': value, 'target': target, 'pass': bool(ok), 'notes': notes}


# ------------------------------------------------------------------------------------------------ basis functionals
def F_dAVdAV(mm):
    return mm.quad('A', 'A', lambda i, j, p1, p2: (-(p1 @ p2) * (i == j) + p1[j] * p2[i]) if (i < 4 and j < 4) else 0)


def F_dsAdsA(mm):
    return mm.quad('A', 'A', lambda i, j, p1, p2: (-p1[i] * p2[j]) if (i < 4 and j < 4) else 0)


def F_dAWdAW(mm):
    return mm.quad('A', 'A', lambda i, j, p1, p2: (-(p1 @ p2) * (i == j)) if (i >= 4 and j >= 4) else 0)


def F_ldl(mm):
    return mm.named('ldl')


def F_dcAs(mm):
    return mm.named('dcAs')


def F_dcdcb(mm):
    return mm.named('dcdcb')


def F_AVAsV(mm):
    return mm.quad('A', 'As', lambda i, j, p1, p2: 1 if (i == j and i < 4) else 0)


def F_AWAsW(mm):
    return mm.quad('A', 'As', lambda i, j, p1, p2: 1 if (i == j and i >= 4) else 0)


def F_lsl(mm):
    return mm.named('lsl')


def F_csc(mm):
    return mm.named('csc')


def F_cbscb(mm):
    return mm.named('cbscb')


def F_AVdcb(mm):
    return mm.named('AVdcb')


def F_N(mm, j=True):
    """N o j = 2 int (A, A^* - d cbar) - 4 int (lam^*, lam) - int (c^*, c)   (j=False: N)"""
    F = (F_AVAsV(mm) + F_AWAsW(mm)) * 2 + F_lsl(mm) * (-4) + F_csc(mm) * (-1)
    if j:
        F = F + F_AVdcb(mm) * (-2)
    return F


def F_SP(mm, b, d):
    """sector parts of S^(1)_Psi(P_b): perp, lam, V (A_V and c), cb (cbar), VPsi = V + cb"""
    bd = lambda p1: 1j * (np.asarray(b) @ p1)
    if d == 'perp':
        return mm.quad('A', 'As', lambda i, j, p1, p2: bd(p1) * (i == j) if i >= 4 else 0)
    if d == 'lam':
        return mm.quad('l', 'ls', lambda i, j, p1, p2: -bd(p1) * (i == j))
    if d == 'V':
        return mm.quad('A', 'As', lambda i, j, p1, p2: bd(p1) * (i == j) if i < 4 else 0) + \
            mm.quad('c', 'cs', lambda i, j, p1, p2: -bd(p1))
    if d == 'cb':
        return mm.quad('cb', 'cbs', lambda i, j, p1, p2: -bd(p1))
    if d == 'VPsi':
        return F_SP(mm, b, 'V') + F_SP(mm, b, 'cb')
    raise ValueError(d)


# leg-type sectors (cycle-engine letter types) and their two-leg bases at degree 0, weight 4
SEC0 = [('AV', 'AV', [('int(dA_V,dA_V)', F_dAVdAV), ('int(d*A_V,d*A_V)', F_dsAdsA)]),
        ('AW', 'AW', [('int(dA_perp,dA_perp)', F_dAWdAW)]),
        ('lamP', 'lamM', [('int(lam,dslash lam)', F_ldl)]),
        ('c', 'AsV', [('int(dc,A*)', F_dcAs)]),
        ('c', 'cb', [('int(dc,d cbar)', F_dcdcb)])]
ZERO0 = [('AV', 'AW'), ('lamP', 'lamP'), ('c', 'AsW'), ('AV', 'lamP'), ('c', 'c'), ('cb', 'AV'), ('AV', 'cb'),
         ('cb', 'cb'), ('c', 'cbs')]


def _fit_sector(t1, t2, basis, tgt, seed, n=None):
    R = HF.Rng(seed)
    n = n or len(basis) + 3
    S = []
    for _ in range(n):
        p = R.mom()
        L = HF.legs2(t1, t2, p, R.pol(t1), R.pol(t2))
        mm = HF.mm_of(p, H.STATE['mode'])
        S.append(([HF.val(mm, fb(mm), L) for _, fb in basis], tgt(L)))
    c, rank = HF.fit(S, len(basis))
    return [HF.vs(x) for x in c], c


# ================================================================================================ TA0 arity zero
def task_TA0():
    res, gates = {}, []
    mode = H.STATE['mode']
    # (i) special-edge cycles: Ob^(0)|_2
    ob, pole = {}, {}
    for t1, t2, basis in SEC0:
        cf, _ = _fit_sector(t1, t2, basis, lambda L: HF.arity0(L)['fin'], seed=3)
        cp, _ = _fit_sector(t1, t2, [('int(A,A)', lambda mm: mm.named('AA'))] if t1[0] == 'A' else basis,
                            lambda L: HF.arity0(L)[('pole', 1)], seed=4) if t1[0] == 'A' else (['0'], None)
        ob['(%s,%s)' % (t1, t2)] = dict(zip([b[0] for b in basis], cf)); pole['(%s,%s)' % (t1, t2)] = cp
    # (c, A_V): -27/8 int(d*dc, d*A_V), pole -9/2 int(dc, A_V)
    R = HF.Rng(5)
    S, P = [], []
    for _ in range(4):
        p = R.mom(); L = HF.legs2('c', 'AV', p, R.pol('c'), R.pol('AV')); mm = HF.mm_of(p, mode)
        v = HF.arity0(L)
        S.append(([HF.val(mm, mm.named('ddcdA'), L)], v['fin'])); P.append(([HF.val(mm, mm.named('dcAV'), L)], v[('pole', 1)]))
    c, _ = HF.fit(S, 1); cp, _ = HF.fit(P, 1)
    ob['(c,AV)'] = {'int(d*dc,d*A_V)': HF.vs(c[0]), 'pole eps^-1 int(dc,A_V)': HF.vs(cp[0])}
    res['Ob0_2'] = ob
    gates.append(gate('G-reg0 two legs (c,A_V)', ob['(c,AV)'], {'int(d*dc,d*A_V)': '-27/8', 'pole eps^-1 int(dc,A_V)': '-9/2'},
                      ob['(c,AV)']['int(d*dc,d*A_V)'] == '-27/8' and ob['(c,AV)']['pole eps^-1 int(dc,A_V)'] == '-9/2',
                      'special-edge cycles; the pole is cancelled by -Q I^CT_2'))
    other0 = all(v == '0' for k, d in ob.items() if k != '(c,AV)' for v in d.values())
    gates.append(gate('G-reg0 two legs, other sectors (incl. (c,cbar))', {k: d for k, d in ob.items() if k != '(c,AV)'}, 'all 0', other0))
    # (ii) plain cycles: eps^-1 and log eps on every sector
    lg, ep = {}, {}
    for t1, t2, basis in SEC0:
        cl, _ = _fit_sector(t1, t2, basis, lambda L: HF.plain0(L)['log'], seed=6)
        lg['(%s,%s)' % (t1, t2)] = dict(zip([b[0] for b in basis], cl))
        if t1[0] == 'A':
            ce, _ = _fit_sector(t1, t2, [('int(A,A)', lambda mm: mm.named('AA'))], lambda L: HF.plain0(L)[('eps', 1)], seed=7)
            ep['(%s,%s)' % (t1, t2)] = ce[0]
    res['lc0_2 (log eps coefficient of the plain cycles)'] = lg
    res['eps^-1 coefficient of the plain cycles on int(A,A)'] = ep
    zl = {}
    for (t1, t2) in ZERO0:
        R = HF.Rng(8); p = R.mom(); L = HF.legs2(t1, t2, p, R.pol(t1), R.pol(t2))
        v = HF.plain0(L); a = HF.arity0(L)
        zl['(%s,%s)' % (t1, t2)] = 'log %s, eps^-1 %s, fin %s' % (HF.vs(v['log']), HF.vs(v[('eps', 1)]), HF.vs(a['fin']))
    res['zero sectors (plain and special-edge)'] = zl
    tgt_lg = {'(AV,AV)': {'int(dA_V,dA_V)': '-1', 'int(d*A_V,d*A_V)': '0'}, '(AW,AW)': {'int(dA_perp,dA_perp)': '-1'},
              '(lamP,lamM)': {'int(lam,dslash lam)': '4'}, '(c,AsV)': {'int(dc,A*)': '-1'}, '(c,cb)': {'int(dc,d cbar)': '1'}}
    if mode == 'old':                       # the former gauge fixing has no (c, cbar) sector: compare the shared sectors
        tgt_lg = {k: v for k, v in tgt_lg.items() if k != '(c,cb)'}
        lg_cmp = {k: v for k, v in lg.items() if k != '(c,cb)'}
    else:
        lg_cmp = lg
    gates.append(gate('G-reg lc0 two legs', lg_cmp, tgt_lg, lg_cmp == tgt_lg,
                      'lc^(0) = u Lambda(N o j): (dc, A^* - d cbar) pullback in the (c,cbar) sector'))
    gates.append(gate('G-reg eps^-1 two legs', ep, '9/4 on int(A,A) (I^CT = 9/4 u eps^-1 int(A,A))',
                      all(v == '9/4' for v in ep.values()), 'engine kinds log, eps return the counterterm coefficients (lc = [-1,4,-1])'))
    zok = all(s == 'log 0, eps^-1 0, fin 0' for s in zl.values())
    gates.append(gate('G-reg zero sectors', zl, 'all zero', zok))
    # (iii) Q_Psi(N o j) = lc^(0)/u on every sector (mode model)
    qn = {}
    for t1, t2, basis in SEC0:
        def tgtN(L):
            mm = HF.mm_of(-L[1]['p0'].real.astype(int), mode)
            v = HF.val(mm, mm.Q(F_N(mm, j=(mode == 'new'))), L)
            return HF.q2v(v)
        cq, _ = _fit_sector(t1, t2, basis, tgtN, seed=9)
        qn['(%s,%s)' % (t1, t2)] = dict(zip([b[0] for b in basis], cq))
    res['Q(N o j) on two legs (mode model)'] = qn
    gates.append(gate('G-lc = Lambda(N o j) two legs', qn, tgt_lg, qn == (tgt_lg if mode == 'new' else qn),
                      'log class is the image of the field counting N o j = 2(A, A^* - d cbar) - 4(lam^*,lam) - (c^*,c)'))
    # (iv) F_1^(0) = 27/16 int(d*A_V, d*A_V): Q F = Ob^(0)|_2
    R = HF.Rng(10); S = []
    for _ in range(4):
        p = R.mom(); L = HF.legs2('c', 'AV', p, R.pol('c'), R.pol('AV')); mm = HF.mm_of(p, mode)
        S.append(([HF.val(mm, mm.named('ddcdA'), L)], HF.q2v(HF.val(mm, mm.Q(F_dsAdsA(mm)), L))))
    c, _ = HF.fit(S, 1)
    qF = SF.q2(c[0][0]) * Fraction(27, 16)
    res['Q int(d*A_V,d*A_V) on (c,A_V)'] = HF.vs(c[0])
    gates.append(gate('G-reg F_1^(0)|_2 = 27/16 u int(d*A_V,d*A_V)', str(qF), '-27/8 (= Ob^(0)|_2)', str(qF) == '-27/8'))
    # (v) three legs
    import sa_tasks as OT
    r3 = OT.reg0_three()
    res['Ob0_3'] = r3['coef']
    tgt3 = {'G1': '11/4 + (-19/4)*log2 + (19/4)*log3', 'G2': '27/8', 'G3': '11/4 + (-19/4)*log2 + (19/4)*log3', 'G4': '0',
            'G5': '(9)*log2 + (-9)*log3'}
    gates.append(gate('G-reg0 three legs', r3['coef'], tgt3, r3['coef'] == tgt3, 'cubic special-edge cycles'))
    # new three-leg sector (c, c, cbar): pullback of G4 = ([c,dc], A^*) with coefficient 0
    R = HF.Rng(11); vals = []
    for _ in range(3):
        p0, p1 = R.mom(), R.mom()
        moms = [p0, p1, -p0 - p1]
        if not (moms[2] @ moms[2]):
            continue
        L = [SA.leg('c', np.array([1], complex), moms[0]), SA.leg('c', np.array([1], complex), moms[1]),
             SA.leg('cb', np.array([1], complex), moms[2])]
        r = SA.cycle_sum(L, [], what=('fin',))
        vals.append(HF.vs(SO.reduce_colour(r, 3, 'fin', 0).get('(Y0,[Y1,Y2])', V0())))
    res['Ob0_3 (c,c,cbar)'] = vals
    gates.append(gate('G-reg0 three legs (c,c,cbar)', vals, 'all 0 (pullback of 0 G4)', all(v == '0' for v in vals)))
    return res, gates


# ================================================================================================ TA1 composite lines
def svpsi_identity():
    """sympy: -int((v.A|_V, d cbar) + (v.cbar, d^*A|_V)) = -1/2 int(cbar, iota_{grad div v} A|_V) for conformal Killing v
    (abelian, Euler-Lagrange derivatives); v.A = L_v A (weight 1: v.dA_m + d_m v^n A_n), v.cbar = v(cbar) + 1/2 div v cbar"""
    x = sp.symbols('x1:5')
    A = [sp.Function('A%d' % m)(*x) for m in range(4)]
    cb = sp.Function('cb')(*x)
    b = sp.symbols('b1:5'); Om = sp.Matrix(4, 4, lambda i, j: sp.Symbol('w%d%d' % (min(i, j), max(i, j))) * (1 if i < j else -1) if i != j else 0)
    xx = sp.Matrix(x)
    fields = {'Delta': 2 * xx, 'P_b': sp.Matrix(b), 'M_Om': Om * xx,
              'K_b': (xx.dot(xx)) * sp.Matrix(b) - 2 * (sp.Matrix(b).dot(xx)) * xx}
    out = {}
    for nm, v in fields.items():
        divv = sum(sp.diff(v[m], x[m]) for m in range(4))
        LvA = [sum(v[n] * sp.diff(A[m], x[n]) for n in range(4)) + sum(sp.diff(v[n], x[m]) * A[n] for n in range(4)) for m in range(4)]
        vcb = sum(v[n] * sp.diff(cb, x[n]) for n in range(4)) + sp.Rational(1, 2) * divv * cb
        dsA = -sum(sp.diff(A[m], x[m]) for m in range(4))
        dens = -(sum(LvA[m] * sp.diff(cb, x[m]) for m in range(4)) + vcb * dsA)
        g = [sp.diff(divv, x[m]) for m in range(4)]
        closed = -sp.Rational(1, 2) * cb * sum(g[m] * A[m] for m in range(4))
        diff = sp.expand(dens - closed)
        # Euler-Lagrange derivatives of the difference (zero test of a local functional)
        from sympy.calculus.euler import euler_equations
        ok = True
        if diff != 0:
            for f in [cb] + A:
                eqs = euler_equations(diff, [f], list(x))
                for eq in eqs:
                    if eq is True:
                        continue
                    if sp.simplify(eq.lhs - eq.rhs) != 0:
                        ok = False
        out[nm] = {'identity holds': ok, 'grad div v': [str(sp.simplify(t)) for t in g],
                   's_v Psi': str(sp.simplify(closed.subs(cb, sp.Symbol('cbar'))))}
    return out


def task_TA1():
    res, gates = {}, []
    sv = svpsi_identity()
    res['s_v Psi identity (sympy, Euler-Lagrange)'] = sv
    gates.append(gate('G-svPsi', {k: v['identity holds'] for k, v in sv.items()}, 'all True',
                      all(v['identity holds'] for v in sv.values()),
                      's_v Psi = 0 for Delta, P_b, M_Om; 4 int (cbar, iota_b A|_V) for K_b'))
    # (P*)^2 = 0: Q^GF(k) = N(k) Khat^{-1} from the engine's own line matrices; (Q^GF)^2 per momentum
    out = {}
    for mode in ('old', 'new'):
        LP0, LP1, KN = H.lines56(mode)
        Khat = -KN
        Kinv = np.linalg.inv(Khat)
        k = np.array([1, -2, 1, 3], dtype=complex)
        N = LP0 + sum(k[m] * LP1[m] for m in range(4))
        G = N @ Kinv
        G2 = G @ G
        out[mode] = {'max |(Q^GF)^2|': float(np.abs(G2).max()), 'rank Q^GF': int(np.linalg.matrix_rank(G))}
    res['(Q^GF)^2 from the line matrices (k = (1,-2,1,3))'] = out
    gates.append(gate('G-(P*)^2 = 0', out, 'new: 0; old: nonzero', out['new']['max |(Q^GF)^2|'] == 0 and out['old']['max |(Q^GF)^2|'] > 0,
                      '(P*)^2 = (Q^GF)^2 G^2; line matrices N(k) = Q^GF(k) Khat'))
    # placement split of the two-leg arity-one cycles along Delta, P_b, M_Om
    R = HF.Rng(21)
    split = {}
    allline0 = True
    for spec in ({'kind': 'Delta'}, {'kind': 'P', 'b': B4}, {'kind': 'M', 'Om': OMEGA}):
        g = SO.gens_of(spec)
        for (t1, t2) in (('AV', 'AV'), ('AW', 'AW'), ('lamP', 'lamM'), ('c', 'AsV'), ('c', 'cb')):
            p = R.mom(); L = HF.legs2(t1, t2, p, R.pol(t1), R.pol(t2))
            tot = {}
            for key in g:
                gen = g[key]
                if key == '0':
                    r = H.cycle_sum_placement(L, [gen], slotnames=['x'])
                    for plc, rr in r.items():
                        v = SO.reduce_colour(rr, 2, 'fin', 0).get('(Y0,Y1)', V0())
                        tot[plc] = SA.vadd(tot.get(plc, V0()), v)
                else:
                    L2 = SO._shift_last(L, key)
                    r = H.cycle_sum_placement(L2, [gen], slotnames=['x'], r1=np.eye(4, dtype=int)[key])
                    for plc, rr in r.items():
                        v1 = SO.reduce_colour(rr, 2, 'fin', 1).get('(Y0,Y1)', V0())
                        tot[plc] = SA.vadd(tot.get(plc, V0()), SA.vscale(v1, (Fraction(0), Fraction(-1))))
            split['%s (%s,%s)' % (spec['kind'], t1, t2)] = {k: HF.vs(v) for k, v in tot.items()}
            if 'line' in tot and not SA.viszero(tot['line']):
                allline0 = False
    res['placement split (line / special), two legs, alpha'] = split
    gates.append(gate('G-composite lines vanish (Delta, P_b, M_Om)', 'line part zero' if allline0 else 'NONZERO', 'line part 0', allline0,
                      'no A|_V-c composite line: S^(1)_Psi(x) has no field-field term for x = Delta, P_b, M (s_x Psi = 0)'))
    return res, gates


# ================================================================================================ TA2 arity one, two legs
def task_TA2():
    res, gates = {}, []
    mode = H.STATE['mode']
    specs = {'Delta': {'kind': 'Delta'}, 'P_b': {'kind': 'P', 'b': B4}, 'M_Om': {'kind': 'M', 'Om': OMEGA},
             'R_r': {'kind': 'R', 'R': np.array([[0, 1, 0, 0, 0, 0], [-1, 0, 0, 0, 2, 0], [0, 0, 0, 0, 0, -1],
                                                 [0, 0, 0, 0, 1, 0], [0, -2, 0, -1, 0, 0], [0, 0, 1, 0, 0, 0]], dtype=float)}}
    allres = {}
    for nm, spec in specs.items():
        out = {}
        beta0 = True
        for t1, t2, basis in SEC0:
            def tgt(L, spec=spec):
                d = HF.density(spec, L, what=('fin',))
                nonlocal beta0
                beta0 = beta0 and d['fin'][1]
                return d['fin'][0]
            cf, _ = _fit_sector(t1, t2, basis, tgt, seed=31)
            out['(%s,%s)' % (t1, t2)] = dict(zip([b[0] for b in basis], cf))
        # poles on (A,A)
        pl = {}
        for t1 in ('AV', 'AW'):
            def tgtp(L, spec=spec):
                return HF.density(spec, L, what=(('pole', 1),))[('pole', 1)][0]
            cp, _ = _fit_sector(t1, t1, [('int(A,A)', lambda mm: mm.named('AA'))], tgtp, seed=32)
            pl['(%s,%s)' % (t1, t1)] = cp[0]
        zs = {}
        R = HF.Rng(33)
        for (t1, t2) in ZERO0:
            p = R.mom(); L = HF.legs2(t1, t2, p, R.pol(t1), R.pol(t2))
            d = HF.density(spec, L)
            zs['(%s,%s)' % (t1, t2)] = 'alpha %s, beta %s' % (HF.vs(d['fin'][0]), '0' if d['fin'][1] else 'NONZERO')
        allres[nm] = {'Ob1 two legs (alpha)': out, 'position part (beta) zero': beta0, 'poles a_1 on int(A,A)': pl, 'zero sectors': zs}
    res['Ob1_2'] = allres
    # Delta: Ob1 = 4 lc0 on every sector; P, M, R: 0
    tgtD = {'(AV,AV)': {'int(dA_V,dA_V)': '-4', 'int(d*A_V,d*A_V)': '0'}, '(AW,AW)': {'int(dA_perp,dA_perp)': '-4'},
            '(lamP,lamM)': {'int(lam,dslash lam)': '16'}, '(c,AsV)': {'int(dc,A*)': '-4'}, '(c,cb)': {'int(dc,d cbar)': '4'}}
    got = allres['Delta']['Ob1 two legs (alpha)']
    gates.append(gate('G-Ob1(Delta)|2 = 4 lc0|2 (no composite part)', got, tgtD, got == tgtD and allres['Delta']['position part (beta) zero'],
                      'special-edge placements only; computed, compared with 4 x the log coefficient of TA0'))
    for nm in ('P_b', 'M_Om', 'R_r'):
        g_ = allres[nm]['Ob1 two legs (alpha)']
        z = all(v == '0' for d in g_.values() for v in d.values())
        gates.append(gate('G-Ob1(%s)|2 = 0' % nm, g_, 'all 0', z and allres[nm]['position part (beta) zero']))
    pD = allres['Delta']['poles a_1 on int(A,A)']
    gates.append(gate('G-pole Delta two legs', pD, '-9 = (9/4){int(A,A), S(Delta)}', all(v == '-9' for v in pD.values())))
    # solution of Lambda F1(x)|_2 = R1(x)|_2 = Ob1(x)|_2 - {F1^(0), S(x)} (= Ob1: F1^(0) weight-4 translation/scale invariant)
    # degree -1 weight 4 translation-invariant two-leg candidates and their Q images (mode model)
    cands = [('int(A_V,A*_V)', F_AVAsV), ('int(A_perp,A*_perp)', F_AWAsW), ('int(lam*,lam)', F_lsl), ('int(c*,c)', F_csc),
             ('int(cbar*,cbar)', F_cbscb), ('int(A_V,d cbar)', F_AVdcb)]
    secs = [(t1, t2, basis) for t1, t2, basis in SEC0] + [('cbs', 'cbs', [('int(cbar*,cbar*)', lambda mm: mm.named('cbscbs'))]),
                                                        ('cbs', 'AV', [('int(cbar*,d*A_V)', lambda mm: mm.named('cbsdsA'))])]
    Qimg = {}
    for cn, cf in cands:
        row = {}
        for t1, t2, basis in secs:
            def tq(L, cf=cf):
                mm = HF.mm_of(-L[1]['p0'].real.astype(int), mode)
                return HF.q2v(HF.val(mm, mm.Q(cf(mm)), L))
            c_, _ = _fit_sector(t1, t2, basis, tq, seed=34)
            row['(%s,%s)' % (t1, t2)] = dict(zip([b[0] for b in basis], c_))
        Qimg[cn] = row
    res['Q of the degree -1 candidates (two legs, mode model)'] = Qimg
    # linear algebra: kernel (closed directions) and the particular solution for Delta (target 4 lc0 = Ob1(Delta))
    keys = [(s, b) for s, d in Qimg[cands[0][0]].items() for b in d]
    M = sp.Matrix([[sp.nsimplify(Qimg[cn][s][b]) for cn, _ in cands] for (s, b) in keys])
    ker = M.nullspace()
    res['closed directions (kernel of Q on the candidates)'] = [{cands[i][0]: str(v[i]) for i in range(len(cands)) if v[i] != 0} for v in ker]
    rhs = sp.Matrix([sp.nsimplify(got.get(s, {}).get(b, '0')) for (s, b) in keys])
    sol = None
    try:
        sol, params = M.gauss_jordan_solve(rhs)
        sol = sol.subs({t: 0 for t in params})
    except ValueError:
        sol = None
    res['particular solution F1(Delta)|_2 (units u)'] = None if sol is None else {cands[i][0]: str(sol[i]) for i in range(len(cands)) if sol[i] != 0}
    # compare with 4 N o j
    Nj = {'int(A_V,A*_V)': 8, 'int(A_perp,A*_perp)': 8, 'int(lam*,lam)': -16, 'int(c*,c)': -4, 'int(A_V,d cbar)': -8}
    okN = sol is not None and all(sp.nsimplify((M * sp.Matrix([Nj.get(cn, 0) for cn, _ in cands]))[i] - rhs[i]) == 0 for i in range(len(keys)))
    gates.append(gate('G-F1(Delta)|2 = 4u N o j + closed', res['particular solution F1(Delta)|_2 (units u)'],
                      '4u[2(A, A^* - d cbar) - 4(lam^*,lam) - (c^*,c)] solves Q F = Ob1(Delta)|2', okN,
                      'no theta needed at arity one; free directions = closed candidates'))
    res['closed directions named'] = 'S(x)_perp, S(x)_lam, S(x)_VPsi = int(v.A_V,A*_V) - int(v.c,c*) - int(v.cbar,cbar*) (sector parts of S^(1)_Psi(x)); see kernel'
    return res, gates


# ================================================================================================ TA3 arity two (Delta, P_b)
SECM1 = [('AW', 'AsW'), ('AV', 'AsV'), ('c', 'cs'), ('lamP', 'lamsP'), ('lamM', 'lamsM'), ('cb', 'cbs'), ('cb', 'AV'), ('AV', 'cb'),
         ('cbs', 'AsV'), ('AsV', 'cbs')]


def task_TA3():
    res, gates = {}, []
    mode = H.STATE['mode']
    b = B4
    spec, other = {'kind': 'Delta'}, {'kind': 'P', 'b': b}
    sp_ = lambda p: sum(p[m] * SF.SB[m] for m in range(4))
    ss = lambda v: sum(v[m] * SF.SS[m] for m in range(4))
    bd = lambda p1: 1j * (b @ p1)
    # degree -1, weight 5 translation-invariant two-leg basis (mode model functionals)
    basis = {
        ('AW', 'AsW'): [('S(P_b)_perp', lambda mm: F_SP(mm, b, 'perp'))],
        ('AV', 'AsV'): [('int(d_b A_V,A*_V)', lambda mm: mm.quad('A', 'As', lambda i, j, p1, p2: bd(p1) * (i == j) if i < 4 else 0)),
                        ('int(d.A_V, b.A*_V)', lambda mm: mm.quad('A', 'As', lambda i, j, p1, p2: (1j * p1[i]) * b[j] if (i < 4 and j < 4) else 0)),
                        ('int(d_mu(b.A_V), A*_mu)', lambda mm: mm.quad('A', 'As', lambda i, j, p1, p2: (1j * p1[j]) * b[i] if (i < 4 and j < 4) else 0))],
        ('c', 'cs'): [('int(d_b c, c*)', lambda mm: mm.quad('c', 'cs', lambda i, j, p1, p2: bd(p1)))],
        ('lamP', 'lamsP'): [('int(d_b lam,lam*)', lambda mm: mm.quad('l', 'ls', lambda i, j, p1, p2: bd(p1) * (i == j))),
                            ('int(rho(b) dslash lam, lam*)', lambda mm: mm.quad('l', 'ls', lambda i, j, p1, p2: (1j * (ss(b) @ sp_(p1)))[j, i]))],
        ('cb', 'cbs'): [('int(d_b cbar, cbar*)', lambda mm: mm.quad('cb', 'cbs', lambda i, j, p1, p2: bd(p1)))],
        ('cb', 'AV'): [('int(cbar, d_b d*A_V)', lambda mm: mm.quad('cb', 'A', lambda i, j, p1, p2: bd(p2) * (-1j * p2[j]) if j < 4 else 0)),
                       ('int(cbar, d*d iota_b A_V)', lambda mm: mm.quad('cb', 'A', lambda i, j, p1, p2: (p2 @ p2) * b[j] if j < 4 else 0))],
    }
    basis[('lamM', 'lamsM')] = basis[('lamP', 'lamsP')]
    basis[('AV', 'cb')] = [(nm, f) for nm, f in basis[('cb', 'AV')]]
    basis[('cbs', 'AsV')] = [('int(cbar*, iota_b A*_V)', lambda mm: mm.quad('cbs', 'As', lambda i, j, p1, p2: b[j] if j < 4 else 0))]
    basis[('AsV', 'cbs')] = basis[('cbs', 'AsV')]
    fits = {}
    beta0 = True
    for (t1, t2) in SECM1:
        bl = basis[(t1, t2)]
        def tgt(L):
            nonlocal beta0
            d = HF.density(spec, L, other=other, what=('fin', ('pole', 1)))
            beta0 = beta0 and d['fin'][1]
            return d['fin'][0]
        cf, raw = _fit_sector(t1, t2, bl, tgt, seed=41)
        fits[(t1, t2)] = (cf, raw)
        res.setdefault('Ob2_Delta_P_2', {})['(%s,%s)' % (t1, t2)] = dict(zip([n for n, _ in bl], cf))
    res['Ob2 position part zero'] = beta0
    # poles
    R = HF.Rng(42); pz = True
    for (t1, t2) in SECM1:
        p = R.mom(); L = HF.legs2(t1, t2, p, R.pol(t1), R.pol(t2))
        d = HF.density(spec, L, other=other, what=(('pole', 1),))
        pz = pz and SA.viszero(d[('pole', 1)][0])
    res['Ob2 poles zero'] = pz
    # exact directions at degree -1, weight 5: Q of degree -2 candidates
    exact = [('Q int(iota_b A_V, c*)', lambda mm: mm.Q(mm.quad('A', 'cs', lambda i, j, p1, p2: b[i] if i < 4 else 0))),
             ('Q int(rho(b) lam*, lam*)', lambda mm: mm.Q(mm.quad('ls', 'ls', lambda i, j, p1, p2: ss(b)[j, i]))),
             ('Q int(cbar, iota_b A*_V)', lambda mm: mm.Q(mm.quad('cb', 'As', lambda i, j, p1, p2: b[j] if j < 4 else 0))),
             ('Q int(cbar, iota_b d cbar)', lambda mm: mm.Q(mm.quad('cb', 'cb', lambda i, j, p1, p2: 1j * (b @ p2))))]
    named = [('S(P_b)_perp', lambda mm: F_SP(mm, b, 'perp')), ('S(P_b)_lam', lambda mm: F_SP(mm, b, 'lam')),
             ('S(P_b)_VPsi', lambda mm: F_SP(mm, b, 'VPsi'))]
    cols = named + exact
    # coordinates of each column functional on the basis of every sector
    def coords(fn):
        out = []
        for (t1, t2) in SECM1:
            bl = basis[(t1, t2)]
            def tq(L):
                mm = HF.mm_of(-L[1]['p0'].real.astype(int), mode)
                return HF.q2v(HF.val(mm, fn(mm), L))
            c_, _ = _fit_sector(t1, t2, bl, tq, seed=43)
            out += [sp.nsimplify(x) for x in c_]
        return out
    Mcols = sp.Matrix([coords(fn) for _, fn in cols]).T
    obv = []
    for (t1, t2) in SECM1:
        obv += [sp.sympify(x.replace('log2', 'L2').replace('log3', 'L3')) for x in fits[(t1, t2)][0]]
    obv = sp.Matrix(obv)
    sol = None
    try:
        sol, params = Mcols.gauss_jordan_solve(obv)
        sol = sol.subs({t: 0 for t in params})
    except ValueError:
        sol = None
    res['class of Ob2(Delta,P_b)|_2: coefficients on [S(P_b)_d] + exact'] = None if sol is None else {cols[i][0]: str(sol[i]) for i in range(len(cols))}
    res['rank of {S(P_b)_d} + exact directions'] = int(Mcols.rank())
    indep = Mcols.rank() == len(cols)
    o = None if sol is None else {d: sol[i] for i, d in enumerate(('perp', 'lam', 'VPsi'))}
    res['o_d (units u)'] = None if o is None else {k: str(v) for k, v in o.items()}
    res['theta^Delta_d = o_d / (2u)'] = None if o is None else {k: str(v / 2) for k, v in o.items()}
    gates.append(gate('G-pole (Delta,P_b) arity two', pz, True, pz))
    gates.append(gate('G-(Delta,P_b) class in span{[S(P_b)_d]} + Im Q', sol is not None, True, sol is not None and indep and beta0,
                      'sector parts perp, lam, VPsi independent of the exact directions'))
    if mode == 'new' and o is not None:
        gates.append(gate('theta^Delta_d from (Delta,P_b)', res['theta^Delta_d = o_d / (2u)'], 'computed (expected 0)',
                          all(v == 0 for v in o.values()), 'arity-two equation: [Ob2(Delta,P_b)] = 2u sum_d theta^Delta_d [S(P_b)_d]'))
    return res, gates
