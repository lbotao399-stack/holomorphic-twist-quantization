"""Expand ordered form products. Coefficients precede differential forms."""
from color import GQ, gq


def form_products():
    # i,j form degrees in the displayed order. The second coefficient has
    # parity parity0+j. All signs from moving its form past the first one
    # are included by the order used in gauge_cubic and matter_cubic.
    def entry(i, j, parity0):
        return gq((-1)**(i + j + i * (parity0 + j)))

    gg = [(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (2, 0)]
    left = [(0, 0), (0, 1), (1, 0), (0, 2), (2, 0), (1, 1)]
    xg = [entry(i, j, 1) for i, j in gg]
    xm = {"L": [entry(i, j, 0) for i, j in left],
          "R": [(-1)**(i*j) * entry(j, i, 1) for i, j in left]}
    return xg, xm, {"L": gq(-1), "R": gq(1)}


def dolbeault_adjoint(columns):
    # The real-momentum basis has Q(v)^dagger = Q(w)^T with w and v interchanged.
    result = {}
    for source, column in columns.items():
        for dest, val in column.items():
            result.setdefault(dest, {})[source] = GQ(val.re, -val.im)
    return result
