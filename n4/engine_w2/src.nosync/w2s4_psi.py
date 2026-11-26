"""Lane W2 session 4: generic psi (two-leg local functionals of degree -2) of position degree <= 2 and the canonical data of
their Q-images on a configuration, vectorised.

A family is a list of (deg, s1, s2, der): every monomial of degree deg (deg 0: (), 1: x^mu, 2: x^r x^s, r <= s) times
int phi_{s1}^T E_{ij} phi_{s2} (every i, j), with der = None (no derivative) or der = 1 (one derivative d_nu on the s1 leg,
every nu: factor i k_nu of the s1 field's momentum).  For s1 == s2 (identical slots) only i <= j (symmetric pairing).
Canonical data of a position-dependent density (w2dens.canon, last leg at -p - r):
   x^mu      : alpha += -i d_mu w(0),  beta^mu += -i w(0)
   x^r x^s   : alpha += -d_r d_s w(0), beta^s += -d_r w(0), beta^r += -d_s w(0), gamma^{rs} += -w(0)   (r < s)
   x^r x^r   : alpha += -d_r^2 w(0),  beta^r += -2 d_r w(0), gamma^{rr} += -w(0)
(five-point stencils of w2dens; the values are polynomials of degree <= 4 in r).  Component order: alpha, beta^0..3,
gamma^{rs} (r <= s, w2dens.MONOS2)."""
import itertools, math
import numpy as np
import w2dens as D
import w2_xieta as XE
E4 = np.eye(4)
MONOS = {0: [()], 1: [(m,) for m in range(4)], 2: D.MONOS2}
G_IDX = {k: 5 + i for i, k in enumerate(D.MONOS2)}


def labels(fam):
    out = []
    for (deg, s1, s2, der) in fam:
        for mono in MONOS[deg]:
            for i in range(D.DIM[s1]):
                for j in range(i if s1 == s2 else 0, D.DIM[s2]):
                    if der is None:
                        out.append((mono, s1, s2, i, j, None))
                    else:
                        for nu in range(4):
                            out.append((mono, s1, s2, i, j, nu))
    return out


def _points(fam):
    """injection points r needed: 0, t e_mu, t (e_r + e_s)"""
    degs = {f[0] for f in fam}
    pts = [('0', np.zeros(4))]
    if degs & {1, 2}:
        for mu in range(4):
            for t in D.TV[1:]:
                pts.append((('e', mu, t), t * E4[mu]))
    if 2 in degs:
        for (r, s) in D.MONOS2:
            if r < s:
                for t in D.TV[1:]:
                    pts.append((('ee', r, s, t), t * (E4[r] + E4[s])))
    return pts


def canon_rows(qp, fam, labs, t1, u1, t2, u2, p):
    """(len(labs), 15) complex: canonical data of Q(psi_label) on legs (t1, u1, p), (t2, u2, -p - r)"""
    a1 = D.SLOT_OF_LT.get(t1, t1); a2 = D.SLOT_OF_LT.get(t2, t2)
    p = np.asarray(p, dtype=complex)
    qk1 = qp(p)
    vals = {}                                               # point -> {(s1, s2, nu): matrix}
    keys = []
    for (deg, s1, s2, der) in fam:
        if der is None:
            keys.append((s1, s2, None))
        else:
            keys += [(s1, s2, nu) for nu in range(4)]
    keys = list(dict.fromkeys(keys))
    for name, r in _points(fam):
        k2 = -p - r
        qk2 = qp(k2)
        f = {}
        for (s1, s2, nu) in keys:
            if nu is None:
                f[(s1, s2, None)] = XE._Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, 1.0, 1.0)
            else:
                f[(s1, s2, nu)] = XE._Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, 1j * p[nu], 1j * k2[nu])
        vals[name] = f
    W1, W2 = D.W1, D.W2
    def line(key, mu):
        return [vals['0'][key]] + [vals[('e', mu, t)][key] for t in D.TV[1:]]
    def line2(key, r, s):
        return [vals['0'][key]] + [vals[('ee', r, s, t)][key] for t in D.TV[1:]]
    def d1(vs):
        return sum(c * v for c, v in zip(W1, vs))
    def d2(vs):
        return sum(c * v for c, v in zip(W2, vs))
    canon = {}                                              # (key, mono) -> list of 15 matrices (None = 0)
    for (deg, s1, s2, der) in fam:
        ks = [(s1, s2, None)] if der is None else [(s1, s2, nu) for nu in range(4)]
        for key in ks:
            for mono in MONOS[deg]:
                c = [None] * 15
                if deg == 0:
                    c[0] = vals['0'][key]
                elif deg == 1:
                    mu = mono[0]
                    vs = line(key, mu)
                    c[0] = -1j * d1(vs); c[1 + mu] = -1j * vs[0]
                else:
                    r, s = mono
                    if r == s:
                        vs = line(key, r)
                        c[0] = -d2(vs); c[1 + r] = -2 * d1(vs); c[G_IDX[(r, r)]] = -vs[0]
                    else:
                        vr, vs_, vrs = line(key, r), line(key, s), line2(key, r, s)
                        c[0] = -(d2(vrs) - d2(vr) - d2(vs_)) / 2
                        c[1 + s] = -d1(vr); c[1 + r] = -d1(vs_); c[G_IDX[(r, s)]] = -vr[0]
                canon[(key, mono)] = c
    out = np.zeros((len(labs), 15), dtype=complex)
    for n, (mono, s1, s2, i, j, nu) in enumerate(labs):
        c = canon[((s1, s2, nu), mono)]
        for comp in range(15):
            M = c[comp]
            if M is None:
                continue
            if s1 == s2 and nu is None and i != j:
                out[n, comp] = M[i, j] + M[j, i]
            else:
                out[n, comp] = M[i, j]
    return out


# ------------------------------------------------------------------------------------------------ any position degree (<= 3)
MONOS3 = [(r, s, t) for r in range(4) for s in range(r, 4) for t in range(s, 4)]
MONOS[3] = MONOS3
COMP = {(): 0}
COMP.update({(m,): 1 + m for m in range(4)})
COMP.update({k: 5 + i for i, k in enumerate(D.MONOS2)})
COMP.update({k: 15 + i for i, k in enumerate(MONOS3)})
NCOMP3 = 35
TAY = [()] + [(m,) for m in range(4)] + list(D.MONOS2) + MONOS3          # Taylor monomials of w(r), degree <= 3
PTS = [np.array(v, dtype=float) for v in itertools.product((-1, 0, 1), repeat=4)] + \
      [s * 2 * E4[m] for m in range(4) for s in (1, -1)] + [2 * (E4[m] + E4[n]) for m in range(4) for n in range(m + 1, 4)]
_AF = np.array([[np.prod([r[i] for i in mo]) if mo else 1.0 for mo in TAY] for r in PTS])
_PINV = np.linalg.pinv(_AF)
_FACT = np.array([float(np.prod([math.factorial(mo.count(i)) for i in set(mo)])) if mo else 1.0 for mo in TAY])
TIDX = {mo: i for i, mo in enumerate(TAY)}


def canon_rule(mono, deriv):
    """yield (component index, factor, multi-index of the derivative) for x^mono: component(m minus S) += (-i)^k d^S w(0)"""
    k = len(mono)
    fac = (-1j) ** k
    for S in itertools.product((0, 1), repeat=k):
        dS = tuple(sorted(mono[i] for i in range(k) if S[i]))
        rest = tuple(sorted(mono[i] for i in range(k) if not S[i]))
        yield COMP[rest], fac, dS


def canon_rows_poly(qp, fam, labs, t1, u1, t2, u2, p, ncomp=NCOMP3, check=True):
    """(len(labs), ncomp): canonical data of Q(psi_label) by an exact Taylor fit of w(r) (degree <= 3) on PTS"""
    a1 = D.SLOT_OF_LT.get(t1, t1); a2 = D.SLOT_OF_LT.get(t2, t2)
    p = np.asarray(p, dtype=complex)
    qk1 = qp(p)
    keys = []
    for (deg, s1, s2, der) in fam:
        keys += [(s1, s2, None)] if der is None else [(s1, s2, nu) for nu in range(4)]
    keys = list(dict.fromkeys(keys))
    vals = {key: [] for key in keys}
    for r in PTS:
        k2 = -p - r
        qk2 = qp(k2)
        for (s1, s2, nu) in keys:
            if nu is None:
                vals[(s1, s2, nu)].append(XE._Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, 1.0, 1.0))
            else:
                vals[(s1, s2, nu)].append(XE._Mcoef(qk1, qk2, s1, s2, a1, u1, a2, u2, 1j * p[nu], 1j * k2[nu]))
    tay = {}
    for key, vs in vals.items():
        Wm = np.array([v.ravel() for v in vs])                  # (npts, entries)
        C = _PINV @ Wm                                          # Taylor coefficients
        if check:
            res = float(np.abs(_AF @ C - Wm).max())
            assert res < 1e-8, ('Taylor fit residual (degree > 3?)', key, res)
        shp = vs[0].shape
        tay[key] = (C * _FACT[:, None]).reshape((len(TAY),) + shp)   # derivatives d^alpha w(0)
    out = np.zeros((len(labs), ncomp), dtype=complex)
    for n, (mono, s1, s2, i, j, nu) in enumerate(labs):
        Tm = tay[(s1, s2, nu)]
        sym = (s1 == s2 and nu is None and i != j)
        for comp, fac, dS in canon_rule(mono, None):
            if comp >= ncomp:
                continue
            v = Tm[TIDX[dS]][i, j] + (Tm[TIDX[dS]][j, i] if sym else 0)
            out[n, comp] += fac * v
    return out
