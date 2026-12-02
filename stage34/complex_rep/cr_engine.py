#!/usr/bin/env python3
"""Stage 34 / complex_rep: the Stage 23/24/31 heat-kernel engine restricted to a gauge theory with COMPLEX matter.

Embedding.  The engine realizes colour as gl(NT) double-line matrices (one elementary matrix E_ij per momentum mode)
with one adjoint chiral multiplet and W = y tr(phi^3)/3, Wbar = ybar tr(phibar^3)/3.  Split NT = NG + NF and keep
  * vector-multiplet fields (V, lambda, lambdabar, D, c, cprime, Bprime and their antifields) only on gauge colours
    (i, j) with i, j < NG:            gauge algebra g = gl(NG);
  * chiral-multiplet fields (phi, psi, F, phibar, psibar, Fbar and antifields) only on the other colours:
      (i, a) i < NG <= a : Q_i^a   in the fundamental  N  of gl(NG)  (NF flavours),
      (a, i)             : Qt_a^i  in the antifundamental  Nbar,
      (a, b) a, b >= NG  : S_ab    gauge singlets (NF^2 of them).
The restricted action is the general N=1 action of gl(NG) with R = N x NF + Nbar x NF + NF^2 singlets and
      W = y tr(phi^3)/3 |_restricted = y tr(Q S Qt) + y tr(S^3)/3           (NF = 1: W = y S Qt.Q + y S^3/3)
(every gl(NG) generator preserves the block decomposition, so every vertex of the restricted theory is a vertex of
the adjoint theory with legs on allowed colours, and conversely).  The restriction is consistent: every dropped field
X has s X = 0 on the subspace of kept fields (checked by cme_checks.py through the CME of the restricted vertices).
R = N + Nbar + 1 is the vector-like, anomaly-free "SQCD with one flavour and a singlet" of the brief, with gl(NG)
in place of su(NG); its u(1) has charges (+1, -1, 0) and tr_R t_A = 0 (no tadpole, no FI term generated).

The filter is applied in `field`, so vertices, quartic vertices, letters and propagators see only allowed fields.
Usage: import cr_engine as CE; CE.configure(NG, NT); md = CE.BlockPairModes() / CE.BlockGenModes({...}).
"""
from pathlib import Path
import itertools, json, sys

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "stage31" / "oneloop"))
import ol_engine as E  # noqa: E402

QP, MK, MC, Exact = E.QP, E.MK, E.MC, E.Exact
NP, NF_FIELDS = E.NP, E.NF
NAMES = E.NAMES
VECTOR = set(MC.BLOCKS[0][1])
CHIRAL = set(MC.BLOCKS[1][1])
SECTORS_ALL = E.SECTORS_ALL
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)

CFG = {"NG": 2, "NT": 3}


def configure(NG, NT):
    CFG["NG"], CFG["NT"] = NG, NT


def is_gauge_colour(col):
    return col[0] < CFG["NG"] and col[1] < CFG["NG"]


def allowed(index, col):
    """is the field `index` (0..39) allowed on a mode of colour col"""
    return is_gauge_colour(col) if index in VECTOR else not is_gauge_colour(col)


def colours():
    return list(itertools.product(range(CFG["NT"]), repeat=2))


def gauge_colours():
    return [c for c in colours() if is_gauge_colour(c)]


def matter_colours():
    return [c for c in colours() if not is_gauge_colour(c)]


def rev(c):
    return tuple(c)[::-1]


class BlockMixin:
    def field(self, index):
        return MC.CF([(Exact.const(1), (self.idx[m] * NP + index,), self.colour[m], self.mom[m])
                      for m in self.active if allowed(index, self.colour[m])], MC.PARITY[index])


class BlockPairModes(BlockMixin, QP.PairModes):
    """modes k1 = q, k2 = q - b, k3 = q - b - c, p1 = b, p2 = c, p0 = -b - c (and negatives)"""


class BlockGenModes(BlockMixin, E.GenModes):
    """general modes (name -> (a, b, c): a q + b p_b + c p_c)"""


def vertex(md, triple, sectors=SECTORS_ALL):
    return E.vertex(md, triple, sectors)


def quartic(md, modes4, sectors=SECTORS_ALL):
    return E.quartic(md, modes4, sectors)


def trace_nonzero(cols):
    """some cyclic ordering of the elementary matrices E_c (c in cols) has a nonzero trace"""
    n = len(cols)
    for perm in itertools.permutations(range(1, n)):
        order = (0,) + perm
        ok = all(cols[order[k]][1] == cols[order[(k + 1) % n]][0] for k in range(n))
        if ok:
            return True
    return False


# ------------------------------------------------------------------------------------------------ letters
# letter -> (field index of the representative generator, description)
LETTER_FIELD = {"c": "c", "b": "lambda_-^ddagger", "g": "bar_phi", "be": "psi_+",
                "lb1": "bar_lambda_dot+", "lb2": "bar_lambda_dot-"}
LETTER_PARITY = {"c": 1, "b": 0, "g": 0, "be": 1, "lb1": 1, "lb2": 1}
LETTER_KIND = {"c": "gauge", "b": "gauge", "g": "matter", "be": "matter", "lb1": "gauge", "lb2": "gauge"}


def letter(md, name, mode, dots=""):
    """letter polynomial at a mode; lb1, lb2 = bar_lambda_{dot +}, bar_lambda_{dot -} (single generators)"""
    col = md.colour[mode]
    assert (LETTER_KIND[name] == "gauge") == is_gauge_colour(col), (name, col)
    if name in ("lb1", "lb2"):
        deriv = sp.Integer(1)
        for da in dots:
            deriv *= sum(sp.I * MC.SIG[mu][0, int(da) - 1] * md.momS[mode][mu] for mu in range(4))
        return {(md.idx[mode] * NP + NAMES.index(LETTER_FIELD[name]),): Exact.const(sp.expand(deriv))}
    return QP.PairModes.letter(md, name, mode, dots)


def show(md, poly):
    return [{"fields": md.describe(m), "coefficient": str(sp.expand(c.sym() if hasattr(c, "sym") else c))}
            for m, c in poly.items() if c]


def show_sym(md, d):
    return [{"fields": md.describe(m), "coefficient": str(v)} for m, v in d.items() if v != 0]


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, indent=1, default=str) + "\n")
