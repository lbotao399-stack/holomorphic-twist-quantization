#!/usr/bin/env python3
"""Stage 26: Feynman-parameter ring with the adjoint chiral multiplet (species-aware fermions, scalar and auxiliary
lines, ordered-trace colour for the superpotential).  External field codes: 'L' gaugino, 'LP' matter fermion,
'Sb' phibar, 'S' phi, 'V', 'c', 'cb'."""
import itertools, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mmodel as MM
import fp as FP
import bmhv as B


def fkey(s):
    return "LP" if (s.f == "L" and MM.species(s) == "P") else s.f


class MatterMixin:
    def den_line(self, slot):
        return slot.f not in MM.CONST_LINE

    def propagator(self, sa, sb, mom_first, ax_a, ax_b):
        E = self.E
        if sa.f in ("S", "Sb"):
            return [(E.inv_sq(mom_first), [], False)]
        if sa.f in ("F", "Fb") or sa.f == "D":
            return [(E.scalar(-1.0), [], False)]
        return super().propagator(sa, sb, mom_first, ax_a, ax_b)

    def run(self, X, seq, externals, tag="", order=None):
        E = self.E
        verts = [X] + list(seq)
        L = len(seq)
        results = defaultdict(lambda: defaultdict(dict))
        ext_types = sorted(f for f, _, _ in externals)
        for terms in itertools.product(*[v.terms for v in verts]):
            if order is not None and sum(t.order for t in terms) + sum(v.order for v in seq) != order:
                continue
            choices = []
            for vi, t in enumerate(terms):
                idx = range(len(t.slots))
                choices.append([(a, b) for a in idx for b in idx if a != b])
            for legs in itertools.product(*choices):
                lines = []
                okl = True
                for li in range(L + 1):
                    if li == 0:
                        a = (0, legs[0][0])
                        b = (1, legs[1][0]) if L else (0, legs[0][1])
                    elif li < L:
                        a = (li, legs[li][1])
                        b = (li + 1, legs[li + 1][0])
                    else:
                        a = (L, legs[L][1]) if L else None
                        b = (0, legs[0][1])
                    sa = terms[a[0]].slots[a[1]]
                    sb = terms[b[0]].slots[b[1]]
                    if not MM.can_line(sa, sb):
                        okl = False
                        break
                    lines.append((a, b))
                if not okl:
                    continue
                ext_slots = [(vi, si) for vi, t in enumerate(terms) for si in range(len(t.slots)) if si not in legs[vi]]
                if sorted(fkey(terms[vi].slots[si]) for vi, si in ext_slots) != ext_types:
                    continue
                if any(terms[vi].slots[si].hat for vi, si in ext_slots):
                    continue
                for perm in itertools.permutations(range(len(externals))):
                    assign = {}
                    okp = True
                    for (vi, si), ei in zip(ext_slots, perm):
                        if fkey(terms[vi].slots[si]) != externals[ei][0]:
                            okp = False
                            break
                        assign[(vi, si)] = ei
                    if not okp:
                        continue
                    self.evaluate(terms, legs, lines, assign, externals, results)
        return results

    def colour(self, terms, line_pairs, assign, externals):
        """F_{xyz} = tr(t_x [t_y, t_z]), T_{xyz} = tr(t_x t_y t_z) (tagged 'T'), deltas"""
        name = {}
        for li, (a, b) in enumerate(line_pairs):
            name[a] = name[b] = f"e{li}"
        for (vi, si), ei in assign.items():
            name[(vi, si)] = externals[ei][2]
        Fs, Ts, deltas = [], [], []
        for vi, t in enumerate(terms):
            loc = {s.col: name[(vi, si)] for si, s in enumerate(t.slots)}

            def m(x):
                if x in loc:
                    return loc[x]
                if x.startswith("_"):
                    return f"{x}{vi}"
                return x
            for c in t.colour:
                if c[0] == "d":
                    deltas.append((m(c[1]), m(c[2])))
                elif c[0] == "T":
                    Ts.append(tuple(m(x) for x in c[1:]))
                else:
                    Fs.append(tuple(m(x) for x in c))
        uf = {}

        def find(x):
            while uf.get(x, x) != x:
                x = uf[x]
            return x
        isdummy = lambda x: x[0] in "e_"
        for a, b in deltas:
            ra, rb = find(a), find(b)
            if ra == rb:
                continue
            if isdummy(ra):
                uf[ra] = rb
            else:
                uf[rb] = ra
        allnames = {x for f in Fs + Ts for x in f} | {x for d in deltas for x in d}
        classes = defaultdict(list)
        for x in allnames:
            classes[find(x)].append(x)
        rep, dpairs = {}, []
        for r, xs in classes.items():
            fixed = sorted(x for x in xs if not isdummy(x))
            rp = fixed[0] if fixed else r
            for x in xs:
                rep[x] = rp
            for y in fixed[1:]:
                dpairs.append((fixed[0], y))
        Fs = [tuple(rep.get(x, x) for x in f) for f in Fs]
        Ts = [tuple(rep.get(x, x) for x in f) for f in Ts]
        for f in Fs:
            if len(set(f)) < 3:
                return None
        dummies = sorted({x for f in Fs + Ts for x in f if isdummy(x)})
        best = None
        for pm in itertools.permutations(range(len(dummies))):
            mp = {d: f"x{pm[i]}" for i, d in enumerate(dummies)}
            sgn, o2 = 1, []
            for f in Fs:
                gg = tuple(mp.get(x, x) for x in f)
                perm = sorted(range(3), key=lambda i: gg[i])
                inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
                sgn *= -1 if inv % 2 else 1
                o2.append(tuple(gg[i] for i in perm))
            for f in Ts:
                gg = tuple(mp.get(x, x) for x in f)
                rots = [gg[i:] + gg[:i] for i in range(3)]
                o2.append(("T",) + min(rots))
            o2 = tuple(sorted(o2, key=str))
            if best is None or str(o2) < str(best[1]):
                best = (sgn, o2)
        return best[0], (best[1], tuple(sorted(dpairs)))


class MRing(MatterMixin, FP.FPRing):
    pass


class MRingT(MatterMixin, B.Ring):
    """Taylor-mode (general external momenta) matter ring"""
    pass


def planar(ck, N):
    """planar map for colour keys with F triples and ('T', x, y, z) ordered traces (gl(N))"""
    import analyze as AN
    t = AN.glN(N)
    d = len(t)
    F = np.einsum("aij,bjk,cki->abc", t, t, t) - np.einsum("aij,cjk,bki->abc", t, t, t)
    Tt = np.einsum("aij,bjk,cki->abc", t, t, t)
    Fs, ds = ck
    tensors, subs, names = [], [], set()
    for f in Fs:
        if f[0] == "T":
            tensors.append(Tt); subs.append(f[1:]); names |= set(f[1:])
        else:
            tensors.append(F); subs.append(f); names |= set(f)
    for p in ds:
        tensors.append(np.eye(d)); subs.append(p); names |= set(p)
    names = sorted(names | {"A", "B"})
    letters = "".join(chr(ord("a") + i) for i in range(len(names)))
    idx = dict(zip(names, letters))
    legs = [x for x in ("C", "D") if x in names]
    out = "".join(idx[x] for x in ["A", "B"] + legs)
    T = np.einsum(",".join("".join(idx[x] for x in s) for s in subs) + "->" + out, *tensors)
    if len(legs) == 1:
        M = np.einsum("abc,aij,bjk->cik", T, t, t)
        trs = np.einsum("cii->c", t)
        basis = [t, np.einsum("c,ik->cik", trs, np.eye(N))]
        Bm = np.array([b.reshape(-1) for b in basis]).T
        sol, *_ = np.linalg.lstsq(Bm, M.reshape(-1), rcond=None)
        with np.errstate(all="ignore"):
            resid = np.abs(Bm @ sol - M.reshape(-1)).max()
        assert resid < 1e-8, ck
        return sol[0], 0
    M = np.einsum("abcd,aij,bjk->cdik", T, t, t)
    trs = np.einsum("cii->c", t)
    basis = [np.einsum("cij,djk->cdik", t, t), np.einsum("dij,cjk->cdik", t, t),
             np.einsum("cd,ik->cdik", np.einsum("cij,dji->cd", t, t), np.eye(N)),
             np.einsum("c,dik->cdik", trs, t), np.einsum("cik,d->cdik", t, trs),
             np.einsum("c,d,ik->cdik", trs, trs, np.eye(N))]
    Bm = np.array([b.reshape(-1) for b in basis]).T
    sol, *_ = np.linalg.lstsq(Bm, M.reshape(-1), rcond=None)
    with np.errstate(all="ignore"):
        resid = np.abs(Bm @ sol - M.reshape(-1)).max()
    assert resid < 1e-8, ck
    return sol[0], sol[1]


def install_planar():
    import analyze as AN
    AN.planar = planar
