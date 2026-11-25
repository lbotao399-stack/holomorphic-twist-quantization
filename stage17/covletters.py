"""Stage 17: operator letters of the original theory that are not the closed representatives sigma(letter):
the gaugino FIELD lambda-bar_{dot a} and the holomorphic gauge field (the connection of D_a).

Engine of stage 12 (full physical theory, gauge Psi = tr c'(d.V + iD), all fields in the loop).
New letters (coordinates of the vector multiplet at one momentum mode):
    lb1, lb2 : lambda-bar_{dot 1}, lambda-bar_{dot 2}           (odd)
    A1,  A2  : the components of V_mu that multiply like the holomorphic momenta v_1, v_2:
               A1 = -(V_3 + i V_4),  A2 = -(V_1 - i V_2)         (even);  rho(A_a) = 0.
"""
import sys, os
HERE17 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE17, "..", "stage12"))
import entries
from entries import *
OUT17 = os.path.dirname(os.path.abspath(__file__))

EXTRA = {"lb1": ("vector", {6: gq(1)}, 1), "lb2": ("vector", {7: gq(1)}, 1),
         "A1": ("vector", {2: gq(-1), 3: II * gq(-1)}, 0), "A2": ("vector", {0: gq(-1), 1: II}, 0)}
ALL = ["c", "b", "g", "be", "lb1", "lb2", "A1", "A2"]
PARITY = {**{L: v[3] for L, v in LETTERS.items()}, **{L: v[2] for L, v in EXTRA.items()}}
_orig_letter = Setup.letter


def letter(self, L, m):
    if L in EXTRA:
        model, comb, _ = EXTRA[L]
        base, idxs = self.md.idx[m] * NP, MODEL_IDX[model]
        return {(base + idxs[i],): Poly.const(cf) for i, cf in comb.items()}
    return _orig_letter(self, L, m)


Setup.letter = letter
