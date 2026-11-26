"""Engine A (route A), operator side: families F5 and F7 of operator_theory.tex Def def:op-families (ch11 Def
c11-families), two-field part with gauge completion, on shell, every number from the master formula with the
two-body kernels Upsilon_x = [eps^0] of the defect cycles (op_kern.ups through op_fam.patch) and the one-body terms of
op_onebody (theta = -1/3 on every sector, phi_A = 22/3, phi_lam = 47/3).

Letters (two-component form of Def c8-twocomp, engine 16-component realisation of step2/twoletter/engine_a):
  n = (1,-i,0,0) (derivative direction D_n, as F3, F4, F6 of this engine), m = (0,0,1,i);
  f = d_n A_m - d_m A_n (two-field part of F_11), three-field part [A_n, A_m];
  psi = lambda_1^i of the su(1|1) sector (cq_su11.PSI: SO(4) weights (i/2, -i/2), SO(6) weights (-,-,-) on the planes
  (4,5), (6,7), (8,9) of the realisation);
  psi3, psi4 = the components of lambda_1 with SO(6) weights (-,+,+) and (+,-,+) (same SO(4) weights as psi);
  Z' = iota_{w'} A with w' the null vector of W_R^perp (x) C with the SO(6) weight of psi3 psi4, read off from the
  engine: the Upsilon^0_Delta output of the pair (psi3, psi4) on the leg set (A_perp, A_V) (R-charge of the output).
F5: basis tr(d^j psi3 d^{N-j} psi4), tr(d^j Z' d^{N-j} f), j = 0..N, gauge completion to three fields.
F7: basis tr(d^j f d^{N-j} psi), j = 0..N, gauge completion to three fields.
On-shell legs: complex null Gaussian momenta; gaugino legs u(q) in the R-weight space dual to the letter, with the
Weyl equation rho(q) u = 0; gauge legs transverse (cq_gluon.onshell_leg); scalar leg conj(w').
D_1 = sum Upsilon^0_Delta - one-body, one-body per letter -(phi_X + theta 2 w_X), so per two-letter state
  F5 (psi3 psi4): -(2 phi_lam + 2 theta (3 + N));  (Z' F): -(2 phi_A + 2 theta (3 + N));
  F7 (F psi): -(phi_A + phi_lam + 2 theta (7/2 + N)).
Targets: -8 u times the eigenvalues of Prop c11-targets (iv), (v)."""
import itertools, math, time
import numpy as np
import sympy as sp
import op_common as C, op_onebody as OB, op_fam as F

E = C.E


def _mods():
    import cq_gops as GO, cq_su11 as S11, cq_fsl2 as F2, cq_gluon as GL
    return GO, S11, F2, GL


NV = np.array([1, -1j, 0, 0]); MV = np.array([0, 0, 1, 1j])
RPLANES = [(4, 5), (6, 7), (8, 9)]
SOPLANES = [(0, 1), (2, 3)]


def _S(M, N):
    return np.asarray(E.SG[M]) @ np.asarray(E.SGB[N]) / 2


def _tos(X):
    return sp.Matrix(X.shape[0], X.shape[1], lambda i, j: sp.nsimplify(complex(X[i, j]).real) + sp.I * sp.nsimplify(complex(X[i, j]).imag))


def psi_R(sv, signs):
    """the lambda component with SO(4) weights (sv i/2, -sv i/2) and SO(6) weights (signs_k i/2) (as ea_su11.psi_vector)"""
    planes = SOPLANES + RPLANES
    target = [sv * sp.I / 2, -sv * sp.I / 2] + [s * sp.I / 2 for s in signs]
    A = sp.Matrix.vstack(*[_tos(_S(*pl)).T - t * sp.eye(16) for pl, t in zip(planes, target)])
    ns = A.nullspace()
    assert len(ns) == 1, (sv, signs, len(ns))
    import ea_su11 as ES
    return ES.as_gauss(ns[0])


def R_projector(signs):
    """projector on the SO(6) weight (signs_k i/2) (S^T eigenvalue convention of psi_vector)"""
    P = np.eye(16, dtype=complex)
    for pl, s in zip(RPLANES, signs):
        St = _S(*pl).T
        t = s * 0.5j
        P = P @ (St + t * np.eye(16)) / (2 * t)
    return P


def _gauss_int(u):
    """rescale a Gaussian-rational vector to coprime Gaussian integers (exact through sympy)"""
    v = [sp.nsimplify(round(z.real, 10)) + sp.I * sp.nsimplify(round(z.imag, 10)) for z in u]
    den = sp.ilcm(*([sp.fraction(sp.re(x))[1] for x in v] + [sp.fraction(sp.im(x))[1] for x in v]))
    w = [complex(sp.N(x * den)) for x in v]
    return np.array([complex(round(z.real), round(z.imag)) for z in w])


_UC = {}


def onshell_uR(q, zeta):
    """gaugino leg: u in lamP with rho(q) u = 0, u in one SO(6) weight space, zeta.u != 0"""
    key = (tuple(complex(x) for x in q), tuple(complex(x) for x in zeta))
    if key in _UC:
        return _UC[key]
    W = sum(complex(q[mu]) * np.asarray(E.SGB[mu]) for mu in range(4))
    B = np.column_stack(E.BASIS['lamP']).astype(complex)
    M = W @ B
    Ms = sp.Matrix(M.shape[0], M.shape[1], lambda i, j: sp.Integer(int(round(M[i, j].real))) + sp.I * int(round(M[i, j].imag)))
    ns = Ms.nullspace()
    sols = [B @ np.array([complex(sp.N(c)) for c in v]) for v in ns]
    best = None
    for signs in itertools.product((1, -1), repeat=3):
        P = R_projector(signs)
        for u in sols:
            ur = P @ u
            if np.max(np.abs(ur)) < 1e-9:
                continue
            if abs(complex(np.dot(zeta, ur))) > 1e-9:
                best = _gauss_int(ur); break
        if best is not None:
            break
    if best is None:
        _UC[key] = None
        return None
    assert np.allclose(W @ best, 0) and np.allclose(np.asarray(E.G5S) @ best, best)
    _UC[key] = best
    return best


# ------------------------------------------------------------------------------------------------ letters
def nullpoly(k):
    return _mods()[2].nullpoly(NV, k)


def lam_letter(zeta):
    return lambda m: ('lamP', zeta, nullpoly(m))


def AW_letter(z):
    return lambda m: ('AW', z, nullpoly(m))


def A_n(j):
    return ('AV', NV.astype(complex), nullpoly(j))


def Dk(letter, k):
    """D_n^k X = d^k X + sum_i C(k, i+1) [d^i A_n, d^{k-1-i} X] to first order in A_n, as [(coef, [letters])]"""
    out = [(1, [letter(k)])]
    for i in range(k):
        c = math.comb(k, i + 1)
        out.append((c, [A_n(i), letter(k - 1 - i)]))
        out.append((-c, [letter(k - 1 - i), A_n(i)]))
    return out


def DkF(k):
    return _mods()[3].DkF(k)


def tr2(a, b):
    """tr(a b) for two expanded factors, kept to three letters"""
    out = []
    for (c1, w1), (c2, w2) in itertools.product(a, b):
        if len(w1) + len(w2) <= 3:
            out.append((c1 * c2, w1 + w2))
    return out


def two_field(o):
    return [(c, w) for c, w in o if len(w) == 2]


# ------------------------------------------------------------------------------------------------ kinematics
def nulls():
    GO, S11, F2, GL = _mods()
    return S11.NULLS


def pick_pairs(cond, npts, seed):
    qs = nulls()
    pairs = [(i, j) for i in range(len(qs)) for j in range(len(qs)) if i != j]
    rng = np.random.default_rng(seed); rng.shuffle(pairs)
    out = []
    for i, j in pairs:
        q1, q2 = qs[i], qs[j]
        if abs(complex(np.dot(q1, q2))) < 1e-9:
            continue
        if not cond(q1, q2):
            continue
        out.append((q1, q2))
        if len(out) == npts:
            break
    assert len(out) == npts, (len(out), npts)
    return out


def lam_ok(zeta, q):
    u = onshell_uR(q, zeta)
    return u is not None and abs(complex(np.dot(zeta, u))) > 1e-9


def gl_ok(q):
    return abs(complex(np.dot(NV, q))) + abs(complex(np.dot(MV, q))) > 1e-9


def find_Zprime(p3, p4, log=print):
    """Z' from the engine: the A_perp output of Upsilon^0_Delta(psi3, psi4) on (A_perp unit e_i, A_V) legs"""
    import op_kern as K
    GO, S11, F2, GL = _mods()
    q1, q2 = pick_pairs(lambda a, b: gl_ok(b), 1, 3)[0]
    e2 = GL.onshell_leg(q2, 2)
    vals = []
    for i in range(6):
        e = np.zeros(6, complex); e[i] = 1
        v = K.ups(('D0',), ('lamP', p3, None), ('lamP', p4, None), [('AW', e, q1), ('AV', e2, q2)])['fin']
        vals.append(complex(float(v[0][0]), float(v[0][1])))
    vals = np.array(vals)
    nz = [i for i in range(6) if abs(vals[i]) > 1e-9]
    log('  F5: Upsilon^0_Delta(psi3, psi4) -> (A_perp e_i, A_V): %s' % [str(np.round(x, 6)) for x in vals])
    assert nz, 'no A_perp output'
    z = vals / vals[nz[0]]
    z = np.array([complex(round(x.real, 9), round(x.imag, 9)) for x in z])
    return z, vals


# ------------------------------------------------------------------------------------------------ fit
def _fit(blocks, legsets, kinds, N, log, tag):
    """blocks: list of basis ops (two-field + gauge completion); legsets: list of leg lists"""
    GO, S11, F2, GL = _mods()
    nb = len(blocks)
    A = sp.Matrix([[F2.symc(GO.op_graded(two_field(o), lg)) for o in blocks] for lg in legsets])
    assert A.rank() == nb, ('basis not independent on the legs', A.rank(), nb)
    out = {}
    caches = {}
    F.patch()
    try:
        for kind in kinds:
            t0 = time.time()
            Y = []
            for lg in legsets:
                row = []
                for o in blocks:
                    kd = 'D0' if kind == 'M0' else ('Pv', tuple(NV))
                    a, b = GO.planar_graded(o, lg, lambda x, y, w, kd=kd: C.GV.kernel(x, y, w, kd), cache=caches.setdefault(str(kd), {}))
                    ya = F2.symv(a)
                    if kind == 'Pn':
                        qs = sum(l[2] for l in lg)
                        ya = ya - sp.Rational(-1, 3) * F2.symc(1j * np.dot(NV, qs)) * F2.symc(GO.op_graded(two_field(o), lg))
                    row.append(sp.expand(ya))
                Y.append(row)
            Y = sp.Matrix(Y)
            if kind == 'Pn':
                z = all(sp.simplify(x) == 0 for x in Y)
                out['Pn'] = {'letter_zero': bool(z), 'seconds': round(time.time() - t0, 1)}
                log('  %s N=%d Pn: residual zero %s (%.1fs)' % (tag, N, z, time.time() - t0))
                continue
            M = sp.simplify((A.H * A).inv() * (A.H * Y))
            res = sp.simplify(A * M - Y)
            exact = all(x == 0 for x in res)
            out['M0'] = {'matrix': [[str(M[i, j]) for j in range(nb)] for i in range(nb)], 'fit_exact': bool(exact),
                         'seconds': round(time.time() - t0, 1)}
            out['_M'] = M
            log('  %s N=%d M0 fit exact %s (%.1fs)' % (tag, N, exact, time.time() - t0))
    finally:
        F.unpatch()
    return out


def _eig(M):
    return sorted([sp.nsimplify(e) for e, m in M.eigenvals().items() for _ in range(m)], key=lambda z: float(sp.re(z)))


TARGET_F5 = {0: [0, 6], 1: [0, 6, 6, 6], 2: [0, 6, 6, 6, 6, sp.Rational(25, 3)],
             3: [0, 6, 6, 6, 6] + [sp.Rational(25, 3)] * 3, 4: [0, 6, 6, 6, 6] + [sp.Rational(25, 3)] * 4 + [sp.Rational(49, 5)]}
TARGET_F7 = {0: [6], 1: [6, 6], 2: [6, 6, sp.Rational(25, 3)], 3: [6, 6, sp.Rational(25, 3), sp.Rational(25, 3)],
             4: [6, 6, sp.Rational(25, 3), sp.Rational(25, 3), sp.Rational(49, 5)]}


def f7(N, log=print, extra=2):
    GO, S11, F2, GL = _mods()
    PSI = S11.PSI
    psi = lam_letter(PSI)
    blocks = [tr2(DkF(j), Dk(psi, N - j)) for j in range(N + 1)]
    nb = len(blocks)
    pts = pick_pairs(lambda a, b: gl_ok(a) and lam_ok(PSI, b), nb + extra, 11)
    legsets = [[('AV', GL.onshell_leg(q1, 1), q1), ('lamP', onshell_uR(q2, PSI), q2)] for q1, q2 in pts]
    r = _fit(blocks, legsets, ('M0', 'Pn'), N, log, 'F7')
    M0 = r.pop('_M')
    th = sp.Rational(-1, 3)
    ob = OB.PHI['A'] + OB.PHI['lam'] + 2 * th * (sp.Rational(7, 2) + N)
    D1 = M0 - ob * sp.eye(nb)
    ev = _eig(D1)
    tgt = sorted([-8 * x for x in TARGET_F7[N]], key=float)
    ok = len(ev) == len(tgt) and all(sp.simplify(a - b) == 0 for a, b in zip(ev, tgt))
    out = {'N': N, 'basis': ['tr(d_n^%d f d_n^%d psi) + gauge completion' % (j, N - j) for j in range(N + 1)],
           'sum_Upsilon0_Delta_matrix': r['M0']['matrix'], 'fit_exact': r['M0']['fit_exact'],
           'one_body_at_action': str(-ob), 'D1_matrix': [[str(D1[i, j]) for j in range(nb)] for i in range(nb)],
           'D1_eigenvalues': [str(x) for x in ev], 'target_-8u_x_Prop_c11-targets_(v)': [str(x) for x in tgt],
           'pass_spectrum': bool(ok), 'Pn_letter_zero': r['Pn']['letter_zero'],
           'seconds': r['M0']['seconds'] + r['Pn']['seconds']}
    log('  F7 N=%d: D1 eig %s target %s, P_n %s' % (N, ev, tgt, r['Pn']['letter_zero']))
    return out


def f5(N, log=print, extra=2):
    GO, S11, F2, GL = _mods()
    p3 = psi_R(+1, (-1, 1, 1)); p4 = psi_R(+1, (1, -1, 1))
    zp, raw = find_Zprime(p3, p4, log=log)
    ezp = np.conj(zp)
    l3, l4, lz = lam_letter(p3), lam_letter(p4), AW_letter(zp)
    bl_psi = [tr2(Dk(l3, j), Dk(l4, N - j)) for j in range(N + 1)]
    bl_zf = [tr2(Dk(lz, j), DkF(N - j)) for j in range(N + 1)]
    blocks = bl_psi + bl_zf
    nb = len(blocks)
    npt = (N + 1) + extra
    pts_psi = pick_pairs(lambda a, b: lam_ok(p3, a) and lam_ok(p4, b), npt, 13)
    pts_zf = pick_pairs(lambda a, b: gl_ok(b), npt, 17)
    legsets = [[('lamP', onshell_uR(q1, p3), q1), ('lamP', onshell_uR(q2, p4), q2)] for q1, q2 in pts_psi] + \
              [[('AW', ezp, q1), ('AV', GL.onshell_leg(q2, 2), q2)] for q1, q2 in pts_zf]
    r = _fit(blocks, legsets, ('M0', 'Pn'), N, log, 'F5')
    M0 = r.pop('_M')
    th = sp.Rational(-1, 3)
    ob_psi = 2 * OB.PHI['lam'] + 2 * th * (3 + N)
    ob_zf = 2 * OB.PHI['A'] + 2 * th * (3 + N)
    OBm = sp.diag(*([ob_psi] * (N + 1) + [ob_zf] * (N + 1)))
    D1 = M0 - OBm
    ev = _eig(D1)
    tgt = sorted([-8 * x for x in TARGET_F5[N]], key=float)
    ok = len(ev) == len(tgt) and all(sp.simplify(a - b) == 0 for a, b in zip(ev, tgt))
    out = {'N': N, 'psi3': [str(x) for x in p3], 'psi4': [str(x) for x in p4], 'Zprime_w': [str(x) for x in zp],
           'basis': ['tr(d_n^%d psi3 d_n^%d psi4) + g.c.' % (j, N - j) for j in range(N + 1)] +
                    ["tr(d_n^%d Z' d_n^%d f) + g.c." % (j, N - j) for j in range(N + 1)],
           'sum_Upsilon0_Delta_matrix': r['M0']['matrix'], 'fit_exact': r['M0']['fit_exact'],
           'one_body_at_action': {'psi3 psi4': str(-ob_psi), "Z' F": str(-ob_zf)},
           'D1_matrix': [[str(D1[i, j]) for j in range(nb)] for i in range(nb)],
           'D1_eigenvalues': [str(x) for x in ev], 'target_-8u_x_Prop_c11-targets_(iv)': [str(x) for x in tgt],
           'pass_spectrum': bool(ok), 'Pn_letter_zero': r['Pn']['letter_zero'],
           'seconds': r['M0']['seconds'] + r['Pn']['seconds']}
    log('  F5 N=%d: D1 eig %s target %s, P_n %s' % (N, ev, tgt, r['Pn']['letter_zero']))
    return out
