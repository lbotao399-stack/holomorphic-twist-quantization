"""Model extension (Stage 25 conventions): the quartic gluon vertex
    -1/4 g^2 tr([V_M, V_N][V_M, V_N]) = -1/4 g^2 F_xab F_xcd V^a_M V^b_N V^c_M V^d_N   (gl(N), tr t_a t_b = delta_ab),
split into (M,N) = (bar,bar), (hat,bar), (bar,hat); the (hat,hat) part needs four internal hat lines and never
enters a one-loop ring with external four-dimensional legs."""
import numpy as np
import pdiag as P
B, MD = P.B, P.MD
g = MD.g


def four_gluon():
    dd = np.eye(4, dtype=complex)
    c = -0.25 * g * g
    col = [("_x", "a", "b"), ("_x", "c", "d")]
    terms = []
    T = np.einsum("mr,ns->mnrs", dd, dd) * c
    terms.append(B.Term([B.Slot("V", "a"), B.Slot("V", "b"), B.Slot("V", "c"), B.Slot("V", "d")], T,
                        colour=col, name="4g_bb"))
    T = dd * c                                     # slots a, c hat (label m); b, d bar: delta_{nu sigma}
    terms.append(B.Term([B.Slot("V", "a", True, "m"), B.Slot("V", "b"), B.Slot("V", "c", True, "m"), B.Slot("V", "d")],
                        T, colour=col, name="4g_hb"))
    terms.append(B.Term([B.Slot("V", "a"), B.Slot("V", "b", True, "n"), B.Slot("V", "c"), B.Slot("V", "d", True, "n")],
                        T, colour=col, name="4g_bh"))
    return B.Vertex("4g", terms, 2)

