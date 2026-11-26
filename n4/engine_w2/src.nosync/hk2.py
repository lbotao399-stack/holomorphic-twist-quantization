"""hk2.py -- extension of the strict-route engine A (step2/strict/action/engine_a and its imports
step2/composite_qsk/{composite,qsk}/engine_a, step2/twoletter/engine_a) to the square-zero gauge fixing of
~/N4_BV_HK2/gf (frame Psi, reduced non-minimal pair (cbar, cbar^*)).

The old modules are imported read-only and re-pointed at run time (activate(mode)) to a 56-component colour-stripped
space: the old 54 components (c 0 | A 1-10 | A^* 11-20 | lambda 21-36 | lambda^* 37-52 | c^* 53) followed by
cbar 54 (odd, Weyl 2, ghost number -1) and cbar^* 55 (even, Weyl 2, ghost number 0).

mode 'old' : former Feynman gauge (lines A(x)A = 2, lambda(x)lambda = i rho(k), c-A^*|_V = -i k_mu), vertices I,
             S^(1)(x) as before (used only for the regression of the extension against the old 54-space engine).
mode 'new' : frame Psi.  Lines A(x)A = 2, lambda(x)lambda = i rho(k), c(x)cbar = -1, cbar(x)c = +1 (no antifield
             component); special edge K_eps - K_0 on the pairs (A,A^*), (lambda,lambda^*), (c,c^*), (cbar,cbar^*);
             interaction I_Psi = I o j  (j: A^*|_V -> A^*|_V - d cbar): the extra cubic vertex -([A,c], d cbar);
             S^(1)_Psi(v) = S^(1)(v) - int (v.cbar, cbar^*) + s_v Psi  (v conformal Killing, v.cbar = v(cbar) + 1/2 div v cbar,
             s_v Psi = -1/2 int (cbar, iota_{grad div v} A|_V): 0 for P, M, Delta, 4 int (cbar, iota_b A|_V) for K_b);
             S^(1)_Psi(xi) = S^(1)(xi) o j = ... + int (Gamma(xi,lambda)|_V, d cbar);
             S^(2)_Psi(x1,x2) = S^(2)(x1,x2) - int (cbar, iota_{u12} d cbar),  u12 = Gamma(eps1, eps2)|_V.
All conventions (vertex function = coefficient of the odd parameters in leg order, Hessian H_jl = d_j d_l with left
derivatives, cubic/quadratic vertex functions scaled by 2, quartic by 8, su(2) orthonormal colour, momenta incoming)
are those of r2_core / ea_core / qa_s1; the extension only adds types."""
import os, sys, itertools, pickle, hashlib
import numpy as np

OLD = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'vendor')   # vendored core of the strict-route engine
SAS = os.path.join(OLD, 'step2', 'strict', 'action', 'engine_a', 'src.nosync')
QSS = os.path.join(OLD, 'step2', 'composite_qsk', 'qsk', 'engine_a', 'src.nosync')
for _p in (SAS, QSS):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import sa_core as SA          # noqa: E402  (imports ea_core, cq_core, cq_gcore, qa_s1)
import sa_ob as SO            # noqa: E402
import sa_fit as SF           # noqa: E402
E, Q, G, S1 = SA.E, SA.Q, SA.G, SA.S1
C = E.C                       # vendored r2_core
import ea_ops as EO           # noqa: E402
import qa_core as QC          # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUTD = os.path.join(os.path.dirname(HERE), 'out.nosync')
os.makedirs(OUTD, exist_ok=True)
np.seterr(all='ignore')

# ------------------------------------------------------------------------------------------------ 56-component layout
NS54, NS56 = 54, 56
CB, CBS = 54, 55
OFS = E.OFS
SD54 = np.asarray(Q.SD).copy()
SD56 = np.concatenate([SD54, np.array([-1, 1], dtype=complex)])
D = C.D
F3 = C.F


def emb(M):
    out = np.zeros((NS56, NS56), dtype=complex)
    out[:NS54, :NS54] = M
    return out


# full-colour layout (r2_core types + cbar, cbar^*)
TYPES56 = list(C.TYPES) + ['cb', 'cbs']
SHAPE56 = dict(C.SHAPE); SHAPE56['cb'] = (D,); SHAPE56['cbs'] = (D,)
SIZE56 = {t: int(np.prod(SHAPE56[t])) for t in TYPES56}
PAR56 = dict(C.PARITY); PAR56['cb'] = 1; PAR56['cbs'] = 0
OFF56 = {}
_o = 0
for _t in TYPES56:
    OFF56[_t] = _o; _o += SIZE56[_t]
NTOT56 = _o
SZS = dict(E.SZ); SZS['cb'] = 1; SZS['cbs'] = 1          # stripped sizes


def ident56(t):
    sz = SIZE56[t]
    return np.eye(sz, dtype=complex).reshape((sz,) + SHAPE56[t])


def V56(legs, terms):
    """multilinear coefficient (odd parameters in the order of legs) of the canonical functions `terms`
    {name: (types, fn)}; the rule of r2_core.V / qa_s1.V_S with the extended parity table"""
    types = [L[0] for L in legs]
    out = 0
    for nm, (can, fn) in terms.items():
        if sorted(can) != sorted(types):
            continue
        slot = [None] * len(legs); used = set()
        for i, t in enumerate(types):
            for j, ct in enumerate(can):
                if ct == t and j not in used:
                    slot[i] = j; used.add(j); break
        pols = [None] * len(can); moms = [None] * len(can)
        for i, j in enumerate(slot):
            pols[j] = legs[i][1]; moms[j] = legs[i][2]
        val = np.transpose(fn(pols, moms), slot)
        odd_req = [slot[i] for i in range(len(legs)) if PAR56[types[i]]]
        sgn = 1
        for x in range(len(odd_req)):
            for y in range(x + 1, len(odd_req)):
                if odd_req[x] > odd_req[y]:
                    sgn = -sgn
        out = out + sgn * val
    return out


def hessian56(terms, bgs, kj, kl):
    H = np.zeros((NTOT56, NTOT56), dtype=complex)
    for tj in TYPES56:
        for tl in TYPES56:
            legs = [(tj, ident56(tj), kj), (tl, ident56(tl), kl)] + [(t, pol[None], m) for (t, pol, m) in bgs]
            v = V56(legs, terms)
            if isinstance(v, int):
                continue
            v = v.reshape(SIZE56[tj], SIZE56[tl])
            sg = (-1) ** (PAR56[tj] * PAR56[tl])
            H[OFF56[tj]:OFF56[tj] + SIZE56[tj], OFF56[tl]:OFF56[tl] + SIZE56[tl]] += sg * v
    return H


_IDX = {}


def strip56(Hfull, cin, cout):
    key = (cin, cout)
    if key not in _IDX:
        ii = np.array([OFF56[t] + a * D + cin for t in TYPES56 for a in range(SZS[t])])
        oo = np.array([OFF56[t] + a * D + cout for t in TYPES56 for a in range(SZS[t])])
        _IDX[key] = (ii, oo)
    ii, oo = _IDX[key]
    return Hfull[np.ix_(ii, oo)].copy()


def _round(M):
    R = np.round(M.real) + 1j * np.round(M.imag)
    assert np.allclose(M, R, atol=1e-9), np.abs(M - R).max()
    return R


def full_pol56(slot, v, colour):
    x = np.zeros(SHAPE56[slot], dtype=complex)
    if slot in ('c', 'cs', 'cb', 'cbs'):
        x[colour] = v[0]
    else:
        x[:, colour] = v
    return x

# ------------------------------------------------------------------------------------------------ interaction vertices
def mom10(k):
    v = np.zeros(10, dtype=complex); v[:4] = k[:4]; return v


def _canon_old(vt):
    can = C.CANON[vt]
    def fn(pols, moms, vt=vt):
        return C.canon(vt, pols, moms)
    return (list(can), fn)


def _AcCb(pols, moms):
    """scaled (x2) vertex function of -int ([A, c], d cbar) = int ([A,c], A^*) at A^*_M = -d_M cbar (M < 4)"""
    a, g, cb = pols
    k = moms[2]
    w = -1j * mom10(k)[:4]
    return 2 * np.einsum('iMp,jq,ke,M,pqe->ijk', a[:, :4, :], g, cb, w, F3, optimize=True)


I_TERMS = {vt: _canon_old(vt) for vt in C.CANON}
IPSI_TERMS = dict(I_TERMS); IPSI_TERMS['AcCb'] = (['A', 'c', 'cb'], _AcCb)
E4 = [np.eye(4, dtype=int)[m] for m in range(4)]
Z4 = np.zeros(4, dtype=complex)


def _build_cubic(terms):
    cub = {}
    for slot in TYPES56:
        for comp in range(SZS[slot]):
            v = np.zeros(SZS[slot]); v[comp] = 1
            pol = full_pol56(slot, v, 0)
            def H(mom, kj, kl):
                return strip56(hessian56(terms, [(slot, pol, mom)], kj, kl), 1, 2)
            h0 = H(Z4, Z4, Z4)
            Hb = [H(E4[m].astype(complex), Z4, Z4) - h0 for m in range(4)]
            Hj = [H(Z4, E4[m].astype(complex), Z4) - h0 for m in range(4)]
            Hl = [H(Z4, Z4, E4[m].astype(complex)) - h0 for m in range(4)]
            test = H(np.array([1, -1, 2, 0], complex), np.array([0, 1, 1, -2], complex), np.array([2, 0, -1, 1], complex))
            pred = h0 + sum(c * Hb[m] for m, c in enumerate([1, -1, 2, 0])) + sum(c * Hj[m] for m, c in enumerate([0, 1, 1, -2])) \
                + sum(c * Hl[m] for m, c in enumerate([2, 0, -1, 1]))
            assert np.allclose(test, pred), (slot, comp)
            if np.abs(h0).sum() + sum(np.abs(x).sum() for x in Hb + Hj + Hl) == 0:
                continue
            cub[(slot, comp)] = tuple(_round(x) if isinstance(x, np.ndarray) else [_round(y) for y in x] for x in (h0, Hb, Hj, Hl))
    return cub


_BLK = {}
_BLKFILE = os.path.join(OUTD, 'blocks56.pkl')


def blocks56():
    if not _BLK:
        if os.path.exists(_BLKFILE):
            _BLK.update(pickle.load(open(_BLKFILE, 'rb')))
        else:
            _BLK['I'] = _build_cubic(I_TERMS)
            _BLK['IPsi'] = _build_cubic(IPSI_TERMS)
            qua = {}
            OLDQ = E.blocks()['qua']
            for key, (w1, w2) in OLDQ.items():
                qua[key] = (emb(w1), emb(w2))
            _BLK['qua'] = qua
            pickle.dump(dict(_BLK), open(_BLKFILE, 'wb'))
    return _BLK


STATE = {'mode': None}


def cubic_full56(ltype, pol, mom):
    B = blocks56()['IPsi' if STATE['mode'] == 'new' else 'I']
    slot = E.SLOT[ltype]
    h0 = np.zeros((NS56, NS56), complex); Hj = [np.zeros((NS56, NS56), complex) for _ in range(4)]
    Hl = [np.zeros((NS56, NS56), complex) for _ in range(4)]
    for comp in range(SZS[slot]):
        c = pol[comp]
        if c == 0 or (slot, comp) not in B:
            continue
        b0, Hb, bj, bl = B[(slot, comp)]
        h0 = h0 + c * (b0 + sum(mom[m] * Hb[m] for m in range(4)))
        for m in range(4):
            Hj[m] = Hj[m] + c * bj[m]; Hl[m] = Hl[m] + c * bl[m]
    return Q.Aff(h0, Hj, Hl, 'cub')


def quartic_full56(polY, polY2):
    QB = blocks56()['qua']
    h0 = np.zeros((NS56, NS56), complex)
    for M in range(10):
        if polY[M] == 0:
            continue
        for N in range(10):
            if polY2[N] == 0:
                continue
            h0 = h0 + polY[M] * polY2[N] * QB[(M, N)][0]
    z = [np.zeros((NS56, NS56), complex) for _ in range(4)]
    return Q.Aff(h0, z, [x.copy() for x in z], 'qua')

# ------------------------------------------------------------------------------------------------ S^(1)(x) terms
_ORIG = {}


def _orig(name):
    return _ORIG[name]


def even_terms56(a=None, om=None, dv=0.0, slots=('A', 'l', 'c'), Wperp=None):
    """old even terms; in mode 'new' plus -int (v.cbar, cbar^*), v.cbar = a.d cbar + (2/4) dv cbar (Weyl weight 2)"""
    T = _orig('even_terms')(a=a, om=om, dv=dv, slots=slots, Wperp=Wperp)
    if STATE['mode'] == 'new' and 'c' in slots:
        aa = np.zeros(4) if a is None else np.asarray(a, dtype=complex)
        def fcb(pols, moms, aa=aa, dv=dv):
            cb, cbs = pols
            k = moms[0]
            der = 1j * complex(np.dot(aa, k[:4]))
            return -2 * (der + 0.5 * dv) * np.einsum('ie,je->ij', cb, cbs, optimize=True)
        T['vcb'] = (['cb', 'cbs'], fcb)
    return T


def sK_term(b, coef=4):
    """s_{K_b} Psi = 4 int (cbar, iota_b A|_V) (scaled x2): the antifield-free vertex of S^(1)_Psi(K_b)"""
    b10 = np.zeros(10, dtype=complex); b10[:4] = np.asarray(b, dtype=complex)[:4]
    def fn(pols, moms, b10=b10):
        cb, A = pols
        return 2 * coef * np.einsum('ie,M,jMe->ij', cb, b10, A, optimize=True)
    return {'sK': (['cb', 'A'], fn)}


def sgrad_term(g):
    """-1/2 int (cbar, iota_g A|_V) with g = grad div v (general s_v Psi), scaled x2"""
    g10 = np.zeros(10, dtype=complex); g10[:4] = np.asarray(g, dtype=complex)[:4]
    def fn(pols, moms, g10=g10):
        cb, A = pols
        return -1.0 * np.einsum('ie,M,jMe->ij', cb, g10, A, optimize=True)
    return {'sgrad': (['cb', 'A'], fn)}


def odd_terms56(xi, which=('T1', 'T2', 'T3', 'T4', 'T5')):
    """old odd terms; in mode 'new' T1 o j adds int (Gamma(xi,lambda)|_V, d cbar)"""
    T = _orig('odd_terms')(xi, which)
    if STATE['mode'] == 'new' and 'T1' in which:
        xi = np.asarray(xi, dtype=complex)
        Gm = np.einsum('A,MAB->MB', xi, S1.SB)[:4]           # Gamma(xi,lam)^M = Gm[M] . lam
        def fT1cb(pols, moms, Gm=Gm):
            l, cb = pols
            k = moms[1]
            return 2 * np.einsum('MB,iBe,je,M->ij', Gm, l, cb, 1j * np.asarray(k[:4], dtype=complex), optimize=True)
        T['T1cb'] = (['l', 'cb'], fT1cb)
    return T


def s2cb_term(u, coef=-1):
    """coef * int (cbar, iota_u d cbar) (scaled x2): vertex function of the ordered legs (cbar_1, cbar_2) is
    coef * i u.(k2 - k1) (cbar_1, cbar_2)"""
    u4 = np.asarray(u, dtype=complex)[:4]
    def fn(pols, moms, u4=u4):
        c1, c2 = pols
        k1, k2 = moms
        w = 1j * complex(np.dot(u4, np.asarray(k2[:4], dtype=complex) - np.asarray(k1[:4], dtype=complex)))
        return 2 * coef * w * np.einsum('ie,je->ij', c1, c2, optimize=True)
    return {'S2cb': (['cb', 'cb'], fn)}


def quad_block56(terms):
    """two-leg block (identity colour) of quadratic terms on the 56-space (scaled x2)"""
    def H(kj, kl):
        return _round(strip56(hessian56(terms, [], kj, kl), 0, 0))
    h0 = H(Z4, Z4)
    E4c = [np.eye(4)[m].astype(complex) for m in range(4)]
    Hj = [H(E4c[m], Z4) - h0 for m in range(4)]
    Hl = [H(Z4, E4c[m]) - h0 for m in range(4)]
    t = H(np.array([1, -1, 2, 0], complex), np.array([0, 1, 1, -2], complex))
    pred = h0 + sum(c * Hj[m] for m, c in enumerate([1, -1, 2, 0])) + sum(c * Hl[m] for m, c in enumerate([0, 1, 1, -2]))
    assert np.allclose(t, pred)
    H01 = strip56(hessian56(terms, [], Z4, Z4), 0, 1)
    assert np.allclose(H01, 0)
    return Q.Aff(h0, Hj, Hl, 'S2')


_CUB56 = {}


def cubic_block56(terms_key, terms, ltype, pol, mom=None):
    """T5 block (no antifield A^*, no cbar): the old 54 block embedded"""
    key = (terms_key, ltype, tuple(np.round(np.asarray(pol), 9).tolist()))
    if key not in _CUB56:
        ns = S1.NS
        S1.NS = NS54                    # the original builds 54 x 54 blocks
        try:
            a = _orig('cubic_block')(terms_key, terms, ltype, pol) if mom is None else _orig('cubic_block')(terms_key, terms, ltype, pol, mom)
        finally:
            S1.NS = ns
        assert a.h0.shape == (NS54, NS54)
        _CUB56[key] = Q.Aff(emb(a.h0), [emb(x) for x in a.Hj], [emb(x) for x in a.Hl], 'S3')
    return _CUB56[key]

# ------------------------------------------------------------------------------------------------ lines
def lines56(mode):
    LP0 = np.zeros((NS56, NS56), complex)
    for M in range(10):
        LP0[OFS['A'] + M, OFS['A'] + M] = 2
    LP1 = []
    for mu in range(4):
        X = np.zeros((NS56, NS56), complex)
        X[OFS['l']:OFS['l'] + 16, OFS['l']:OFS['l'] + 16] = 1j * np.asarray(E.SG[mu])
        if mode == 'old':
            X[OFS['c'], OFS['As'] + mu] = -1j
            X[OFS['As'] + mu, OFS['c']] = -1j
        LP1.append(X)
    if mode == 'new':
        LP0[OFS['c'], CB] = -1          # c (x) cbar = -(-,-)^{-1}
        LP0[CB, OFS['c']] = 1           # cbar (x) c = +(-,-)^{-1}
    KN = emb(np.asarray(_ORIG.get('KN', Q.KN)))
    KN[CB, CBS] = 1; KN[CBS, CB] = 1    # -K0hat on the pair (cbar, cbar^*)
    return LP0, LP1, KN

# ------------------------------------------------------------------------------------------------ activation
def _save_orig():
    if _ORIG:
        return
    _ORIG.update(even_terms=S1.even_terms, odd_terms=S1.odd_terms, quad_block=S1.quad_block,
                 cubic_block=S1.cubic_block, cubic_full=Q.cubic_full, quartic_full=Q.quartic_full,
                 KN=np.asarray(Q.KN).copy(), LP0=np.asarray(Q.LP0).copy(), LP1=[np.asarray(x).copy() for x in Q.LP1],
                 SD=Q.SD.copy())


def activate(mode):
    """re-point the old engine modules to the 56-space in the given mode ('old' or 'new')"""
    assert mode in ('old', 'new')
    _save_orig()
    STATE['mode'] = mode
    for d in (E.SLOT,):
        d['cb'] = 'cb'; d['cbs'] = 'cbs'
    E.SZ['cb'] = 1; E.SZ['cbs'] = 1
    E.PARITY_T['cb'] = 1; E.PARITY_T['cbs'] = 0
    E.BASIS['cb'] = [np.array([1])]; E.BASIS['cbs'] = [np.array([1])]
    E.WEYL['cb'] = E.WEYL['c'] * 0 + 2; E.WEYL['cbs'] = E.WEYL['c'] * 0 + 2
    E.DEG['cb'] = -1; E.DEG['cbs'] = 0
    Q.ROWS['cb'] = [CB]; Q.ROWS['cbs'] = [CBS]
    for mod in (Q, G, SA, S1):
        mod.NS = NS56
    for mod in (Q, G, SA):
        mod.SD = SD56
    LP0, LP1, KN = lines56(mode)
    Q.LP0, Q.LP1, Q.KN = LP0, LP1, KN
    Q.cubic_full = cubic_full56
    Q.quartic_full = quartic_full56
    S1.quad_block = quad_block56
    S1.cubic_block = cubic_block56
    S1.even_terms = even_terms56
    S1.odd_terms = odd_terms56
    SO._GEN.clear()
    _CUB56.clear()
    QC.ZERO = None


def provenance():
    out = {}
    for nm, p in (('sa_core.py', SA.__file__), ('cq_core.py', Q.__file__), ('cq_gcore.py', G.__file__),
                  ('qa_s1.py', S1.__file__), ('ea_core.py', E.__file__), ('r2_core.py', C.__file__),
                  ('qa_core.py', QC.__file__), ('hk2.py', __file__)):
        out[nm] = hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]
    return out


# ------------------------------------------------------------------------------------------------ placement split
def cycle_sum_placement(legs, gens, slotnames=None, r0=None, r1=None, s2=None, what=('fin',)):
    """as sa_core.cycle_sum, the result split by the placement of the S block: 'special' (adjacent to the special
    line 0, i.e. first or last block of the word) or 'line' (both adjacent lines are P(eps,infty)).
    Returns {placement: {colour-word: {what: {t: 5-vector}}}}"""
    import itertools as it
    from fractions import Fraction  # noqa
    nl = len(legs)
    slotnames = slotnames or ['g%d' % g for g in range(len(gens))]
    odd_legs = [i for i in range(nl) if SA.PARITY_T[legs[i]['t']] == 1]
    ghosts = [slotnames[g] for g in range(len(gens)) if gens[g].odd == 0]
    if s2 is not None:
        ghosts = []
    canon = [('L', i) for i in odd_legs] + [('G', gname) for gname in reversed(ghosts)]
    rank = {s: k for k, s in enumerate(canon)}
    out = {}
    for st in SA.partitions(legs, gens, s2):
        nb = len(st)
        items = []
        for b in st:
            if b[0] == 'I1':
                items.append([('I1', b[1])])
            elif b[0] == 'I2':
                items.append([('I2', b[1], b[2]), ('I2', b[2], b[1])])
            else:
                items.append([b])
        for perm in it.permutations(range(nb)):
            seqs = [items[k] for k in perm]
            for choice in it.product(*seqs):
                blks, P0s, P1s, syms, cw = [], [], [], [], []
                spos = []
                for pos, d in enumerate(choice):
                    if d[0] == 'I1':
                        L = legs[d[1]]
                        blks.append(SA.cubic_I(L, d[1])); P0s.append(L['p0']); P1s.append(L['p1'])
                        if SA.PARITY_T[L['t']]:
                            syms.append(('L', d[1]))
                        cw.append(d[1])
                    elif d[0] == 'I2':
                        L1, L2 = legs[d[1]], legs[d[2]]
                        blks.append(SA.quartic_I(L1, L2, d[1], d[2])); P0s.append(L1['p0'] + L2['p0'])
                        P1s.append(L1['p1'] + L2['p1']); cw += [d[1], d[2]]
                    elif d[0] == 'S2':
                        g = d[1]
                        blk, rr0, rr1 = SA.S_block(gens[g], slotnames[g], r0 if g == 0 else None, r1 if g == 0 else None)
                        blks.append(blk); P0s.append(rr0); P1s.append(rr1); spos.append(pos)
                        if gens[g].odd == 0:
                            syms.append(('G', slotnames[g]))
                    elif d[0] == 'S3':
                        g, i = d[1], d[2]
                        L = legs[i]
                        blks.append(SA.S3_block(gens[g], slotnames[g], L, i))
                        rr0 = L['p0'] + (r0 if (g == 0 and r0 is not None) else 0)
                        rr1 = L['p1'] + (r1 if (g == 0 and r1 is not None) else 0)
                        P0s.append(rr0); P1s.append(rr1); spos.append(pos)
                        if gens[g].odd == 0:
                            syms.append(('G', slotnames[g]))
                        cw.append(i)
                    elif d[0] == 'X2':
                        blk, rr0, rr1 = SA.S_block(s2, 'X2', r0, r1)
                        blks.append(blk); P0s.append(rr0); P1s.append(rr1); spos.append(pos)
                sign = SA.perm_sign([rank[s] for s in syms])
                v = SA.eval_word(blks, P0s, P1s, sign, what)
                if v is None:
                    continue
                n = len(blks)
                plc = 'special' if any(j in (0, n - 1) for j in spos) else 'line'
                if len(spos) > 1:
                    plc = '+'.join(sorted('special' if j in (0, n - 1) else 'line' for j in spos))
                key = SA.canon_word(tuple(cw))
                acc = out.setdefault(plc, {}).setdefault(key, {w: {0: SA.vzero(), 1: SA.vzero()} for w in what})
                for w in what:
                    for tt in (0, 1):
                        acc[w][tt] = SA.vadd(acc[w][tt], v[w][tt])
    return out
