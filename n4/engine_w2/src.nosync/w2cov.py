"""Lane W2 session 2: covariant two-leg candidates (w2dens.PF) built from vectors by full contractions.

A candidate is a complete contraction of the vector slots (polarisation index of every vector-valued leg, the parameter
vectors b (and b'), the position x repeated deg times, and one momentum k_l per derivative on leg l) with deltas and at most
one epsilon of V; for (lam, lam^*) the structure is lam^T P_ch X P_ch^T lam^*, X a gamma word in the vectors (SB SS products,
the engine's rho on Sigma, Sigma^*), the remaining vectors dotted.  The position dependence is extracted by polarisation
(x -> e_r, e_r + e_s), so every candidate is an exact PF with monomials x^r x^s (r <= s).
SO(6)_R: only V components of A enter the contractions with V vectors; A_perp only through (A_perp, A^*_perp)."""
import itertools
import numpy as np
import hk2 as H
import w2dens as D
import w2dfun as DF
SB, SS = DF.SB, DF.SS
EPS4 = np.zeros((4, 4, 4, 4))
for _perm in itertools.permutations(range(4)):
    _s = 1
    for _i in range(4):
        for _j in range(_i + 1, 4):
            if _perm[_i] > _perm[_j]:
                _s = -_s
    EPS4[_perm] = _s
G5 = np.asarray(H.E.G5S, complex)
PCH = {'+': 0.5 * (np.eye(16) + G5), '-': 0.5 * (np.eye(16) - G5)}


def matchings(names):
    if not names:
        yield []
        return
    a = names[0]
    for i in range(1, len(names)):
        rest = names[1:i] + names[i + 1:]
        for m in matchings(rest):
            yield [(a, names[i])] + m


def scalar_structs(vnames):
    """all full contractions of the named vectors: ('dot', matching) and ('eps', quad, matching of the rest); duplicates by
    the symmetric repetition of names removed by a canonical key"""
    out, seen = [], set()
    n = len(vnames)
    if n % 2 == 0:
        for m in matchings(list(range(n))):
            key = ('dot', tuple(sorted(tuple(sorted((vnames[a], vnames[b]))) for a, b in m)))
            if key not in seen:
                seen.add(key); out.append(('dot', m, None))
        for quad in itertools.combinations(range(n), 4):
            rest = [i for i in range(n) if i not in quad]
            for m in matchings(rest):
                key = ('eps', tuple(vnames[i] for i in quad), tuple(sorted(tuple(sorted((vnames[a], vnames[b]))) for a, b in m)))
                if key not in seen:
                    seen.add(key); out.append(('eps', m, quad))
    return out


def eval_struct(st, vecs):
    kind, m, quad = st
    v = 1 + 0j
    for a, b in m:
        v *= complex(np.dot(vecs[a], vecs[b]))
    if kind == 'eps':
        v *= complex(np.einsum('ijkl,i,j,k,l->', EPS4, *[vecs[i] for i in quad]))
    return v


def _pf_from_fn(fn, deg, s1, s2):
    """fn(x, k1, k2) -> block (homogeneous of degree deg in x); PF by polarisation"""
    F = D.PF()
    E = np.eye(4)
    if deg == 0:
        F.add((), s1, s2, lambda k1, k2, fn=fn: fn(np.zeros(4), k1, k2))
    elif deg == 1:
        for r in range(4):
            F.add((r,), s1, s2, lambda k1, k2, fn=fn, r=r: fn(E[r], k1, k2))
    else:
        for r in range(4):
            for s in range(r, 4):
                if r == s:
                    F.add((r, r), s1, s2, lambda k1, k2, fn=fn, r=r: fn(E[r], k1, k2))
                else:
                    F.add((r, s), s1, s2, lambda k1, k2, fn=fn, r=r, s=s:
                          fn(E[r] + E[s], k1, k2) - fn(E[r], k1, k2) - fn(E[s], k1, k2))
    return F


def _vec_list(params, deg, ders):
    """vector names: parameters, x (deg times), k_l per derivative"""
    return list(params) + ['x'] * deg + ['k%d' % l for l in ders]


def bos_cands(s1, s2, idx1, idx2, params, deg, ders, rngs=(slice(0, 4), slice(0, 4)), label=''):
    """bosonic sector (s1, s2): idx1/idx2 True if the leg carries a V vector index (A or A^* restricted to V).
    Returns {name: PF}.  params: dict name -> 4-vector."""
    vn = _vec_list(params, deg, ders)
    slots = (['u1'] if idx1 else []) + (['u2'] if idx2 else []) + vn
    out = {}
    D1, D2 = D.DIM[s1], D.DIM[s2]
    for st in scalar_structs(slots):
        def fn(x, k1, k2, st=st):
            vecs = {}
            pv = dict(params)
            vals = []
            for nm in vn:
                if nm == 'x':
                    vals.append(np.asarray(x, dtype=complex))
                elif nm == 'k1':
                    vals.append(1j * np.asarray(k1, dtype=complex)[:4])
                elif nm == 'k2':
                    vals.append(1j * np.asarray(k2, dtype=complex)[:4])
                else:
                    vals.append(np.asarray(pv[nm], dtype=complex))
            M = np.zeros((D1, D2), dtype=complex)
            E4 = np.eye(4)
            I1 = range(4) if idx1 else [None]
            I2 = range(4) if idx2 else [None]
            for i in I1:
                for j in I2:
                    vv = ([E4[i]] if idx1 else []) + ([E4[j]] if idx2 else []) + vals
                    z = eval_struct(st, vv)
                    if z != 0:
                        ii = (rngs[0].start + i) if idx1 else 0
                        jj = (rngs[1].start + j) if idx2 else 0
                        M[ii, jj] += z
            return M
        nm = '%s(%s,%s)|%s|%s' % (label, s1, s2, ''.join(vn), st_name(st, slots))
        out[nm] = _pf_from_fn(fn, deg, s1, s2)
    return out


def st_name(st, slots):
    kind, m, quad = st
    d = '.'.join('%s%s' % (slots[a], slots[b]) for a, b in m)
    if kind == 'eps':
        return 'eps(%s)%s' % (','.join(slots[i] for i in quad), ('.' + d) if d else '')
    return d


def perp_cands(params, deg, ders, s1='A', s2='As', label=''):
    """(A_perp, A^*_perp): delta_IJ times scalar contractions of the V vectors"""
    vn = _vec_list(params, deg, ders)
    out = {}
    for st in scalar_structs(vn):
        def fn(x, k1, k2, st=st):
            vals = []
            for nm in vn:
                vals.append(np.asarray(x, complex) if nm == 'x' else (1j * np.asarray(k1, complex)[:4] if nm == 'k1' else
                            (1j * np.asarray(k2, complex)[:4] if nm == 'k2' else np.asarray(params[nm], complex))))
            M = np.zeros((10, 10), dtype=complex)
            M[4:, 4:] = eval_struct(st, vals) * np.eye(6)
            return M
        out['%sperp|%s|%s' % (label, ''.join(vn), st_name(st, vn))] = _pf_from_fn(fn, deg, s1, s2)
    return out


def rho4(v):
    """rho(v) on Sigma (SB) and Sigma^* (SS) for a V vector (complex 4-vector)"""
    return sum(v[m] * SB[m] for m in range(4)), sum(v[m] * SS[m] for m in range(4))


def lam_cands(params, deg, ders, s1='l', s2='ls', label=''):
    """(lam_ch, lam^*_ch): lam^T P X P^T lam^*, X = rho-words of even length in a subset of the vectors (all orders),
    the remaining vectors fully contracted"""
    vn = _vec_list(params, deg, ders)
    n = len(vn)
    out = {}
    for ch, Pr in PCH.items():
        for L in (0, 2, 4):
            if L > n:
                continue
            for sub in itertools.permutations(range(n), L):
                rest = [i for i in range(n) if i not in sub]
                if (n - L) % 2:
                    continue
                for m in matchings(rest):
                    key = (ch, tuple(vn[i] for i in sub), tuple(sorted(tuple(sorted((vn[a], vn[b]))) for a, b in m)))
                    nm = '%slam%s|%s|%s|%s' % (label, ch, ''.join(vn), ''.join(vn[i] for i in sub),
                                              '.'.join('%s%s' % (vn[a], vn[b]) for a, b in m))
                    if nm in out:
                        continue
                    def fn(x, k1, k2, sub=sub, m=m, Pr=Pr):
                        vals = []
                        for nm_ in vn:
                            vals.append(np.asarray(x, complex) if nm_ == 'x' else (1j * np.asarray(k1, complex)[:4] if nm_ == 'k1' else
                                        (1j * np.asarray(k2, complex)[:4] if nm_ == 'k2' else np.asarray(params[nm_], complex))))
                        s = 1 + 0j
                        for a, b in m:
                            s *= complex(np.dot(vals[a], vals[b]))
                        X = np.eye(16, dtype=complex)
                        for t, i in enumerate(sub):
                            rb, rs = rho4(vals[i])
                            X = X @ (rb if t % 2 == 0 else rs)
                        return s * (Pr @ X @ Pr.T)
                    out[nm] = _pf_from_fn(fn, deg, s1, s2)
    return out


def drop_zero(C):
    out = {}
    for k, F in C.items():
        Fp = D.prune(F)
        if Fp.d:
            out[k] = Fp
    return out


def K_dir_cands(b, maxdeg=2):
    """b-linear covariant degree -1 two-leg functionals of functional weight -1 (density weight 3 + position degree) in
    frame Psi, position degree <= maxdeg.  Sectors (A_V,A^*_V), (A_perp,A^*_perp), (lam_ch,lam^*_ch), (c,c^*), (cbar,cbar^*),
    (cbar,A_V), (cbar^*,A^*_V)."""
    pr = {'b': np.asarray(b, dtype=float)}
    C = {}
    for deg in range(0, maxdeg + 1):
        # (A, A^*), (lam, lam^*), (c, c^*), (cbar, cbar^*): bare weight 4 -> deg - 1 derivatives
        nd = deg - 1
        if nd >= 0:
            for ders in itertools.combinations_with_replacement((1, 2), nd):
                C.update(bos_cands('A', 'As', True, True, pr, deg, ders, label='V'))
                C.update(perp_cands(pr, deg, ders))
                C.update(lam_cands(pr, deg, ders))
                C.update(bos_cands('c', 'cs', False, False, pr, deg, ders, label='c'))
                C.update(bos_cands('cb', 'cbs', False, False, pr, deg, ders, label='cb'))
        # (cbar, A_V): bare weight 3 -> deg derivatives
        for ders in itertools.combinations_with_replacement((1, 2), deg):
            C.update(bos_cands('cb', 'A', False, True, pr, deg, ders, label='cbA'))
        # (cbar^*, A^*_V): bare weight 5 -> deg - 2 derivatives
        if deg >= 2:
            for ders in itertools.combinations_with_replacement((1, 2), deg - 2):
                C.update(bos_cands('cbs', 'As', False, True, pr, deg, ders, label='cbsAs'))
    return drop_zero(C)


def lamstar_cands(params, deg, ders, label=''):
    """(lam^*, lam^*): lam^{*T} P X P' lam^*, X an odd word (SS / SB alternating, both starting letters), P, P' chirality
    projectors (both orders), remaining vectors contracted"""
    vn = _vec_list(params, deg, ders)
    n = len(vn)
    out = {}
    for start in (0, 1):
        for L in (1, 3):
            if L > n:
                continue
            for sub in itertools.permutations(range(n), L):
                rest = [i for i in range(n) if i not in sub]
                if (n - L) % 2:
                    continue
                for m in matchings(rest):
                    for (c1, c2) in (('+', '-'), ('-', '+')):
                        nm = '%slsls%s%s|%d|%s|%s|%s' % (label, c1, c2, start, ''.join(vn), ''.join(vn[i] for i in sub),
                                                         '.'.join('%s%s' % (vn[a], vn[b]) for a, b in m))
                        if nm in out:
                            continue
                        def fn(x, k1, k2, sub=sub, m=m, P1=PCH[c1], P2=PCH[c2], start=start):
                            vals = []
                            for nm_ in vn:
                                vals.append(np.asarray(x, complex) if nm_ == 'x' else (1j * np.asarray(k1, complex)[:4] if nm_ == 'k1' else
                                            (1j * np.asarray(k2, complex)[:4] if nm_ == 'k2' else np.asarray(params[nm_], complex))))
                            s = 1 + 0j
                            for a, b in m:
                                s *= complex(np.dot(vals[a], vals[b]))
                            X = np.eye(16, dtype=complex)
                            for t, i in enumerate(sub):
                                rb, rs = rho4(vals[i])
                                X = X @ (rs if (t + start) % 2 == 0 else rb)
                            return s * (P1 @ X @ P2.T)
                        out[nm] = _pf_from_fn(fn, deg, 'ls', 'ls')
    return out


def K_psi_cands(b, maxdeg=2):
    """b-linear covariant degree -2 two-leg functionals of functional weight -1 (density weight 3 + position degree):
    (A_V, c^*), (lam^*, lam^*), (cbar, A^*_V) at bare weight 5, (cbar, cbar) at bare weight 4"""
    pr = {'b': np.asarray(b, dtype=float)}
    C = {}
    for deg in range(0, maxdeg + 1):
        nd5 = deg - 2
        if nd5 >= 0:
            for ders in itertools.combinations_with_replacement((1, 2), nd5):
                C.update(bos_cands('A', 'cs', True, False, pr, deg, ders, label='Acs'))
                C.update(lamstar_cands(pr, deg, ders))
                C.update(bos_cands('cb', 'As', False, True, pr, deg, ders, label='cbAs'))
        nd4 = deg - 1
        if nd4 >= 0:
            for ders in itertools.combinations_with_replacement((1, 2), nd4):
                C.update(bos_cands('cb', 'cb', False, False, pr, deg, ders, label='cbcb'))
    return drop_zero(C)


def psi_cands(params, fweight, maxdeg=2, mindeg=0):
    """covariant degree -2 two-leg functionals multilinear in the given parameter vectors (each once), functional weight
    fweight (density weight = 4 + fweight + position degree): (A_V,c^*), (lam^*,lam^*), (cbar,A^*_V), (cbar,cbar),
    (c^*,cbar^*), (A_V^*,A_V^*), (A_perp^*, A_perp^*) and (A_perp, c^*)-free (SO(6)) structures"""
    C = {}
    for deg in range(mindeg, maxdeg + 1):
        dw = 4 + fweight + deg
        for (lab, kind, bare) in (('Acs', 'Acs', 5), ('lsls', 'lsls', 5), ('cbAs', 'cbAs', 5), ('cbcb', 'cbcb', 4),
                                  ('cscbs', 'cscbs', 6), ('AsAs', 'AsAs', 6)):
            nd = dw - bare
            if nd < 0:
                continue
            for ders in itertools.combinations_with_replacement((1, 2), nd):
                if kind == 'Acs':
                    C.update(bos_cands('A', 'cs', True, False, params, deg, ders, label='Acs'))
                elif kind == 'lsls':
                    C.update(lamstar_cands(params, deg, ders))
                elif kind == 'cbAs':
                    C.update(bos_cands('cb', 'As', False, True, params, deg, ders, label='cbAs'))
                elif kind == 'cbcb':
                    C.update(bos_cands('cb', 'cb', False, False, params, deg, ders, label='cbcb'))
                elif kind == 'cscbs':
                    C.update(bos_cands('cs', 'cbs', False, False, params, deg, ders, label='cscbs'))
                elif kind == 'AsAs':
                    C.update(bos_cands('As', 'As', True, True, params, deg, ders, label='AsAsV'))
                    C.update(perp_cands(params, deg, ders, s1='As', s2='As', label='AsAs'))
    return drop_zero(C)
