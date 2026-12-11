#!/usr/bin/env python3
"""Stage 38 / deriv_g3: common library.

Re-uses the Stage 36 off-shell reader (stage36/ch3_2_3_5/lib36.py, ops36.py) on top of the Stage 25 one-loop BMHV
ring engine.  New here: derivative letters with their NONLINEAR parts.  Stage 36 run_deriv.py applied d_{+a} only to
the linear letter terms (P.deriv acts on slot 0); at order g^3 the letters f = f_lin + f_nl and E_f = E_lin + E_nl
both carry two-slot terms, and d_{+a} acts on a product by Leibniz:  d_{+a}(X Y) -> i (p_X + p_Y)_{+a}.

Engine conventions (Stage 25/36): weight e^S, nabla = d + g[V, .], colour F_abc = tr(t_a[t_b,t_c]) on su(3), g = 1,
finite parts -2 R_1 in units 1/(16 pi^2); engine letter frak f = (i/2) fhat; the engine computes
s_1((d^I frak f_A)(d^J frak f_B)) = -1/4 s_1((d^I fhat_A)(d^J fhat_B)).  Dictionary to the article (C135):
C^A_BC <-> F_abc, kappa <-> delta, C_2 <-> -6.
"""
import itertools
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
S36 = ROOT / "stage36" / "ch3_2_3_5"
sys.path.insert(0, str(S36))
sys.path.insert(0, str(ROOT / "stage25"))
import lib36 as L          # noqa: E402
import ops36 as O          # noqa: E402

P, MD, B = L.P, L.MD, L.B
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)


def deriv_full(term, dirs):
    """d_{+dirs[0]} ... d_{+dirs[-1]} of a (possibly multi-slot) letter term, by Leibniz: one Term per assignment of
    every derivative to a slot; each derivative multiplies by i p_{+a} of its slot (bar components; d -> i p)."""
    if not dirs:
        return [term]
    n = len(term.slots)
    out = []
    for choice in itertools.product(range(n), repeat=len(dirs)):
        T = term.tensor
        mom = list(term.mom_slots)
        for a, j in zip(dirs, choice):
            vec = np.array([1j * MD.SIG[mu][0, a] for mu in range(4)])
            T = np.multiply.outer(T, vec)
            mom.append(j)
        out.append(B.Term(term.slots, T, mom, term.hat_mom, term.bilinears, term.colour,
                          name=term.name + "".join(f"d{a}s{j}" for a, j in zip(dirs, choice)), order=term.order))
    return out


def dletter(terms, dirs):
    return [t2 for t in terms for t2 in deriv_full(t, dirs)]


def E_ff(dA, dB, full=True):
    """E insertion of (d^dA frak f_A)(d^dB frak f_B) = (d^dA E_f^A)(d^dB f^B) + (d^dA f^A)(d^dB E_f^B), letters with
    their nonlinear parts (full=True) or linear only (full=False, the Stage 36 run_deriv convention)."""
    sel = (lambda ts: ts) if full else P.lin
    fA = dletter(sel(MD.f_part("A")), dA)
    fB = dletter(sel(MD.f_part("B")), dB)
    eA = dletter(sel(MD.E_f("A")), dA)
    eB = dletter(sel(MD.E_f("B")), dB)
    v1 = MD.product(eA, fB, "x")
    v2 = MD.product(fA, eB, "y")
    return B.Vertex("E", v1.terms + v2.terms, 0)


def O_ff(dA, dB, full=True):
    sel = (lambda ts: ts) if full else P.lin
    fA = dletter(sel(MD.f_part("A")), dA)
    fB = dletter(sel(MD.f_part("B")), dB)
    return MD.product(fA, fB, "ff")


gg, g3, gh, D0 = MD.gaugino_gluon(), MD.three_gluon(), MD.ghost_gluon(), MD.delta0()
g4 = L.mext.four_gluon()
ORD = [gg, g3, gh, g4]
EXT2 = [("L", 0, "C"), ("V", 1, "D")]
EXT3 = [("L", 0, "C"), ("V", 1, "D"), ("V", 2, "E")]
