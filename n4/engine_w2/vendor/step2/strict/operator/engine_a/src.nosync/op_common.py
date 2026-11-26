"""Engine A (route A), operator side of the strict Costello route: common imports, value arithmetic, seeded data.

Read-only imports (vendored by path, sha256 recorded in results.json meta):
  step2/twoletter/engine_a/src.nosync            ea_core, ea_kern, ea_ops (+ vendor/r2_core, vendor/cliff)
  step2/composite_qsk/composite/engine_a/src.nosync  cq_core, cq_gcore, cq_eval, cq_gval, cq_ops, cq_gops
  step2/composite_qsk/qsk/engine_a/src.nosync    qa_s1 (vertex blocks of S^(1)(x)), qa_core (defect-cycle enumeration),
                                                 qa_e0 (Q, Q^GF, H, block operators), qa_util
Values: lists of five Gaussian rationals on the basis (1, log2, log3, log5, log7), units hbar/(16 pi^2) with the
su(2)-stripped colour word of the outputs (two outputs on a colour-singlet pair: coefficient in units u)."""
import os, sys, hashlib, json, time, resource
from fractions import Fraction
import numpy as np

SRC = os.path.dirname(os.path.abspath(__file__))
HERE = os.path.dirname(SRC)                                                     # .../operator/engine_a
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))              # project root
TLSRC = os.path.join(ROOT, 'step2', 'twoletter', 'engine_a', 'src.nosync')
CQSRC = os.path.join(ROOT, 'step2', 'composite_qsk', 'composite', 'engine_a', 'src.nosync')
QKSRC = os.path.join(ROOT, 'step2', 'composite_qsk', 'qsk', 'engine_a', 'src.nosync')
CENSUS = os.path.join(ROOT, 'step2', 'composite_qsk', 'qsk', 'theory', 'src.nosync', 'census_qsk.json')
ACTION = os.path.join(ROOT, 'step2', 'strict', 'action')
for _p in (QKSRC, CQSRC, TLSRC, SRC):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import ea_core as E            # noqa: E402
import cq_core as Q            # noqa: E402
import cq_gcore as G           # noqa: E402
import cq_eval as CV           # noqa: E402
import cq_gval as GV           # noqa: E402
import qa_s1 as S1             # noqa: E402
import qa_core as QC           # noqa: E402

NB = 5
BASIS_NAMES = ['1', 'log2', 'log3', 'log5', 'log7']
vzero, vadd, vscale, vstr, viszero = CV.vzero, CV.vadd, CV.vscale, CV.vstr, CV.viszero
ONE = (Fraction(1), Fraction(0))
M1 = (Fraction(-1), Fraction(0))
MI = (Fraction(0), Fraction(-1))
PI = (Fraction(0), Fraction(1))
WEYL = E.WEYL
PAR = Q.PARITY_T
TYPES10 = ['AV', 'AW', 'lamP', 'lamM', 'c', 'AsV', 'AsW', 'lamsP', 'lamsM', 'cs']


def g(z):
    """Gaussian rational from int/Fraction/complex/tuple"""
    if isinstance(z, tuple):
        return (Fraction(z[0]), Fraction(z[1]))
    if isinstance(z, (int, Fraction)):
        return (Fraction(z), Fraction(0))
    z = complex(z)
    return (Fraction(z.real).limit_denominator(1 << 24), Fraction(z.imag).limit_denominator(1 << 24))


def vsub(a, b):
    return vadd(a, vscale(b, M1))


def vneg(a):
    return vscale(a, M1)


def vsum(vs):
    out = vzero()
    for v in vs:
        out = vadd(out, v)
    return out


def vjson(v):
    return vstr(v)


def veq(a, b):
    return viszero(vsub(a, b))


def vdiv(v, z):
    zr, zi = g(z)
    n = zr * zr + zi * zi
    return vscale(v, (zr / n, -zi / n))


def vratio(a, b):
    """a/b if a is a Gaussian-rational multiple of b (component-wise over the log basis), else None"""
    if viszero(b):
        return (Fraction(0), Fraction(0)) if viszero(a) else None
    k = None
    for i in range(NB):
        br, bi = b[i]
        if br == 0 and bi == 0:
            if a[i][0] != 0 or a[i][1] != 0:
                return None
            continue
        n = br * br + bi * bi
        ar, ai = a[i]
        r = ((ar * br + ai * bi) / n, (ai * br - ar * bi) / n)
        if k is None:
            k = r
        elif k != r:
            return None
    return k


def gstr(z):
    return vstr([g(z)] + [(Fraction(0), Fraction(0))] * (NB - 1))


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def provenance():
    out = {}
    for d, names in ((TLSRC, ['ea_core.py', 'ea_kern.py', 'ea_ops.py', 'vendor/r2_core.py', 'vendor/cliff.py']),
                     (CQSRC, ['cq_core.py', 'cq_gcore.py', 'cq_eval.py', 'cq_gval.py', 'cq_ops.py', 'cq_gops.py']),
                     (QKSRC, ['qa_s1.py', 'qa_core.py', 'qa_e0.py', 'qa_util.py', 'qa_tq56.py'])):
        for n in names:
            p = os.path.join(d, n)
            if os.path.exists(p):
                out[os.path.relpath(p, ROOT)] = sha(p)
    return out


class Rng:
    """seeded Gaussian-integer data (letters of definite chirality, legs, momenta)"""

    def __init__(self, seed):
        self.r = np.random.default_rng(seed)

    def gv(self, n, lo=-2, hi=3):
        return np.array([complex(int(a), int(b)) for a, b in zip(self.r.integers(lo, hi, n), self.r.integers(lo, hi, n))])

    def iv(self, n, lo=-2, hi=3):
        return self.r.integers(lo, hi, n)

    def vec(self, t):
        I16 = np.eye(16, dtype=int)
        if t in ('AW', 'AsW'):
            return self.gv(6)
        if t in ('AV', 'AsV'):
            return self.gv(4)
        if t in ('c', 'cs'):
            return np.array([complex(int(self.r.integers(1, 3)), 0)])
        if t == 'lamP':
            return (I16 + S1.G5S) @ self.gv(16)
        if t == 'lamM':
            return (I16 - S1.G5S) @ self.gv(16)
        if t == 'lamsP':
            return (I16 + S1.G5SS) @ self.gv(16)
        if t == 'lamsM':
            return (I16 - S1.G5SS) @ self.gv(16)
        raise ValueError(t)

    def mom(self):
        while True:
            q = self.iv(4)
            if np.any(q) and int(np.dot(q, q)) != 0:
                return q


def cstr(v):
    return [str(complex(x)) for x in np.asarray(v).ravel()]


def deriv_poly(dirs):
    """letter derivative polynomial d_{d1} ... d_{dk} on plane waves: prod_j (i d_j . p) as {exp4: complex}"""
    poly = {(0, 0, 0, 0): 1 + 0j}
    for d in dirs:
        new = {}
        for e, c in poly.items():
            for mu in range(4):
                if d[mu] == 0:
                    continue
                ee = list(e); ee[mu] += 1; ee = tuple(ee)
                new[ee] = new.get(ee, 0) + c * 1j * d[mu]
        poly = {e: c for e, c in new.items() if c != 0}
    return poly


# directions of letter derivatives (generic integer vectors)
DIRS = [np.array([1, 2, -1, 1]), np.array([2, -1, 1, 3]), np.array([-1, 1, 2, 1])]


def letter_derivs(n):
    """(fa, fb) for n letter derivatives: n=1: d1 on X_a; n=2: d1 on X_a, d2 on X_b; n=3: d1 d2 on X_a, d3 on X_b"""
    if n == 0:
        return None, None
    if n == 1:
        return deriv_poly([DIRS[0]]), None
    if n == 2:
        return deriv_poly([DIRS[0]]), deriv_poly([DIRS[1]])
    if n == 3:
        return deriv_poly([DIRS[0], DIRS[1]]), deriv_poly([DIRS[2]])
    raise ValueError(n)


def load_census():
    return json.load(open(CENSUS))['generators']


def rss_mb():
    """current resident set size of this process in MB (ps), fallback to max RSS"""
    try:
        import subprocess
        out = subprocess.run(['ps', '-o', 'rss=', '-p', str(os.getpid())], capture_output=True, text=True, timeout=5)
        return int(out.stdout.strip()) / 1024.0
    except Exception:
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20


def maxrss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20
