#!/usr/bin/env python3
"""Stage 26 two loops: the quartic gauge vertex of S_d = tr(-1/4 F_MN F_MN), F = dV - dV + g[V, V] (Stage 25 normalization):
    -1/4 g^2 F_{xbc} F_{xde} V^b_M V^c_N V^d_M V^e_N,   M, N in d dimensions (bar/hat split, hat labels contracted)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "stage25"))
import bmhv as B
import model as MD


def four_gluon():
    g = MD.g
    c = -0.25 * g * g
    dd = np.eye(4, dtype=complex)
    col = [("_x", "b", "c"), ("_x", "d", "e")]
    terms = []
    T = np.einsum("MP,NQ->MNPQ", dd, dd) * c
    terms.append(B.Term([B.Slot("V", "b"), B.Slot("V", "c"), B.Slot("V", "d"), B.Slot("V", "e")], T, colour=col, name="4g_bbbb"))
    T = dd * c        # M hat (slots b, d), N bar
    terms.append(B.Term([B.Slot("V", "b", True, "m"), B.Slot("V", "c"), B.Slot("V", "d", True, "m"), B.Slot("V", "e")],
                        T, colour=col, name="4g_hbhb"))
    terms.append(B.Term([B.Slot("V", "b"), B.Slot("V", "c", True, "n"), B.Slot("V", "d"), B.Slot("V", "e", True, "n")],
                        T, colour=col, name="4g_bhbh"))
    terms.append(B.Term([B.Slot("V", "b", True, "m"), B.Slot("V", "c", True, "n"), B.Slot("V", "d", True, "m"),
                         B.Slot("V", "e", True, "n")], np.array(c), colour=col, name="4g_hhhh"))
    return B.Vertex("4g", terms, 2)
