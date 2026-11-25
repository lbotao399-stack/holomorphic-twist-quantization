"""Helpers: blockwise exact inverse, polynomial tests."""
import sympy as sp


def components(H):
    n = H.shape[0]
    seen, comps = set(), []
    for s in range(n):
        if s in seen:
            continue
        stack, comp = [s], []
        seen.add(s)
        while stack:
            i = stack.pop()
            comp.append(i)
            for j in range(n):
                if j not in seen and (H[i, j] != 0 or H[j, i] != 0):
                    seen.add(j)
                    stack.append(j)
        comps.append(sorted(comp))
    return comps


def block_inverse(H):
    """exact inverse of a square matrix, one connected block at a time"""
    n = H.shape[0]
    out = sp.zeros(n, n)
    for comp in components(H):
        sub = H.extract(comp, comp)
        det = sp.factor(sub.det(method="berkowitz"))
        adj = sub.adjugate()
        for a, i in enumerate(comp):
            for b, j in enumerate(comp):
                out[i, j] = sp.cancel(adj[a, b] / det)
    return out


def is_poly_matrix(Mx, gens):
    return all(sp.denom(sp.cancel(e)).free_symbols.isdisjoint(set(gens)) for e in Mx)


def zero(Mx):
    return all(sp.expand(e) == 0 for e in Mx)
