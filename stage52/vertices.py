"""Stage 26 action as small Gaussian dyadics times powers of sqrt(2).

Read the polynomial at 1,-1,2 before contracting anything. No fit, no radical
recognition and no numerical inversion of the source-spinor equations.
"""
from functools import cache
from itertools import count
from pathlib import Path
import sys
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
for stage in ("stage25", "stage26", "stage26/chiral"):
    sys.path.insert(0, str(ROOT / stage))

import smodel as SM
import crun as CR
import cring
import ncell as NC
from smodel import MM, MD, CM, B, FP
from ncell import DP, AN, GC, NT
import conventions as CV

# Physical coordinates and their inverse are obtained over the exact field.
SOLDER = sp.Matrix(4, 4, lambda i, j: CV.SIG[j][i // 2, i % 2])
INVERSE = SOLDER.inv()
assert SOLDER * SOLDER.T == sp.Matrix([[0,0,0,-2], [0,0,2,0], [0,2,0,0], [-2,0,0,0]])
assert all(z in (0,1,-1,sp.I,-sp.I) for z in 2 * INVERSE)
assert np.array_equal(MD.C4 @ MD.CI, np.eye(4))
assert B.S_CLIFF == -1
assert np.array_equal(MD.CI,MD.npm(CV.C4.inv()))
for k in range(4):
    assert np.array_equal(MD.GCI[k],MD.npm(CV.GAMMA[k]*CV.C4.inv()))
assert np.array_equal(MD.G5CI,MD.npm(CV.G5*CV.C4.inv()))


def setup(t):
    """Substitute for the scalar sqrt(2) in the existing vertices only."""
    MM.SQ2 = CM.SQ2 = t
    MM.XI_PHI = MM.XI_FB = np.array([-1j * t, 0, 0, 0])
    MM.XI_D = np.array([1, 0, 0, 0], dtype=complex)
    MM.V_F = np.array([1j*t, 0, 0, 0])
    MM.R_PHI = np.array([0, -1j*t, 0, 0])
    for mu, gamma in enumerate(MD.GAM):
        row = MM.XI_UP @ MD.SIG[mu]
        assert np.array_equal(gamma @ MM.XI_PHI, np.r_[0, 0, t*row])
        assert np.array_equal(MM.XI_FB @ MD.C4 @ gamma, np.r_[0, 0, -t*row @ MM.EPS])
        assert np.array_equal(MM.XI_D @ MD.C4 @ gamma, np.r_[0, 0, -1j*row @ MM.EPS])
    MM._uid = count()
    return SM.build(["P"], threshold=None)


def blocks(v):
    return v["verts"] + [v[key] for key in ("DS2", "DS3", "DB", "MIX")]


def metadata(t):
    return (t.name, t.order, tuple((s.f, s.hat, s.label, s.col, MM.species(s)) for s in t.slots),
            t.mom_slots, t.hat_mom, t.bilinears, t.colour, t.tensor.shape)


def classify(a, b, c):
    """Every tensor is homogeneous of degree at most two in the primitive root."""
    assert metadata(a) == metadata(b) == metadata(c)
    possible = [k for k in range(3) if np.array_equal(b.tensor, (-1)**k * a.tensor)
                and np.array_equal(c.tensor, 2**k * a.tensor)]
    if not a.tensor.any():
        assert not b.tensor.any() and not c.tensor.any()
        return 0
    k, = possible
    return k


def dyadic(t):
    # Small primitive entries. Reject rather than rounding any non-lattice input.
    z = t.tensor
    assert np.isfinite(z).all() and np.abs(z).max() <= 32
    for d in range(7):
        q = z * (1 << d)
        if np.array_equal(q.real, np.trunc(q.real)) and np.array_equal(q.imag, np.trunc(q.imag)):
            break
    else:
        raise ArithmeticError((t.name, z))
    entries = []
    for idx in np.ndindex(q.shape):
        if q[idx].real:
            entries.append((idx, int(q[idx].real), False))
        if q[idx].imag:
            entries.append((idx, int(q[idx].imag), True))
    return d, tuple(entries)


@cache
def vertices():
    at_one, at_minus, at_two = [setup(t) for t in (1, -1, 2)]
    # Subsequent source families are independent of t (closed matter letters).
    setup(1)
    for v1, vm, v2 in zip(*map(blocks, (at_one, at_minus, at_two)), strict=True):
        for a, b, c in zip(v1.terms, vm.terms, v2.terms, strict=True):
            a.power = classify(a, b, c)
            a.shift, a.entries = dyadic(a)
    return at_one


@cache
def source(x, y):
    vertices()
    operators = CR.family(x, y)
    for v in (operators["O"], operators["E"]):
        for t in v.terms:
            t.power = 0
            t.shift, t.entries = dyadic(t)
    return operators


if __name__ == "__main__":
    from collections import Counter
    print("action by radical degree", sorted(Counter(t.power for v in blocks(vertices()) for t in v.terms).items()))
    print("operator summands", sum(len(source(x,y)[k].terms) for x,y,_ in NT.fams("P").values() for k in ("O","E")))
