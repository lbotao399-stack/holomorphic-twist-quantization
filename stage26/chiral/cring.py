#!/usr/bin/env python3
"""Stage 26 (chiral): ring with representation-valued colour factors, and their numeric contraction.

Colour keys are canonical lists of factors: F triples (adjoint), ('r'|'rA', species, a, I, J), deltas between fixed
names.  colour_tensor(key, model, spaces) contracts a key numerically for a given gauge algebra and representations,
returning a tensor over the free names in the order given.
External field codes: 'V', 'L' (gaugino), 'c', 'cb', and for matter species m: 'L'+m, 'Sb'+m, 'S'+m, 'F'+m, 'Fb'+m.
"""
import itertools, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import mring as MR
import mmodel as MM
import cmodel as CM
import rep as RP


def fkey(s):
    sp_ = MM.species(s)
    if s.f == "L":
        return "L" if sp_ == "G" else "L" + sp_
    if s.f in ("S", "Sb", "F", "Fb"):
        return s.f + sp_
    return s.f


MR.fkey = fkey


class ColourMixin:
    def colour(self, terms, line_pairs, assign, externals):
        name = {}
        for li, (a, b) in enumerate(line_pairs):
            name[a] = name[b] = f"e{li}"
        for (vi, si), ei in assign.items():
            name[(vi, si)] = externals[ei][2]
        Fs, Rs, Ys, deltas = [], [], [], []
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
                elif c[0] in ("r", "rA"):
                    Rs.append((c[0], c[1], m(c[2]), m(c[3]), m(c[4])))
                elif c[0] in ("Y", "Yb"):
                    Ys.append((c[0],) + tuple(m(x) for x in c[1:]))
                elif c[0] == "T":
                    raise ValueError("ordered traces are not used in the chiral model")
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
        allnames = {x for f in Fs for x in f} | {x for r in Rs for x in r[2:]} | {x for d in deltas for x in d} | \
            {x for y in Ys for x in y[1:]}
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
        Rs = [(r[0], r[1]) + tuple(rep.get(x, x) for x in r[2:]) for r in Rs]
        Ys = [(y[0],) + tuple(rep.get(x, x) for x in y[1:]) for y in Ys]
        for f in Fs:
            if len(set(f)) < 3:
                return None
        dummies = sorted({x for f in Fs for x in f if isdummy(x)} | {x for r in Rs for x in r[2:] if isdummy(x)} |
                         {x for y in Ys for x in y[1:] if isdummy(x)})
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
            for r in Rs:
                o2.append(r[:2] + tuple(mp.get(x, x) for x in r[2:]))
            for y in Ys:
                o2.append((y[0],) + tuple(sorted(mp.get(x, x) for x in y[1:])))
            o2 = tuple(sorted(o2, key=str))
            if best is None or str(o2) < str(best[1]):
                best = (sgn, o2)
            if len(dummies) > 5:
                break
        return best[0], (best[1], tuple(sorted(dpairs)))


class CRing(ColourMixin, MR.MRing):
    pass


class CRingT(ColourMixin, MR.MRingT):
    pass


def colour_tensor(ck, mdl, free):
    """free: list of (name, space) with space 'adj' or a species name; returns the numeric tensor over free names"""
    facs, dps = ck
    F = mdl["F"]
    reps = mdl["reps"]
    space = {n: s for n, s in free}
    tensors, subs = [], []
    for f in facs:
        if f[0] in ("r", "rA"):
            rho = reps[f[1]]
            if f[0] == "rA":
                rho = RP.antisym_part(rho)
            tensors.append(rho); subs.append(f[2:])
            space.setdefault(f[2], "adj")
            space.setdefault(f[3], f[1]); space.setdefault(f[4], f[1])
        else:
            tensors.append(F); subs.append(f)
            for x in f:
                space.setdefault(x, "adj")
    for a, b in dps:
        sa = space.get(a) or space.get(b)
        space.setdefault(a, sa); space.setdefault(b, sa)
        dim = F.shape[0] if sa == "adj" else reps[sa].shape[1]
        tensors.append(np.eye(dim)); subs.append((a, b))
    names = sorted({x for s in subs for x in s} | {n for n, _ in free})
    letters = {n: chr(ord("a") + i) for i, n in enumerate(names)}
    out = "".join(letters[n] for n, _ in free)
    # free names absent from every factor: they must be paired by a delta (otherwise the structure is incomplete)
    used = {x for s in subs for x in s}
    for n, _ in free:
        assert n in used, (ck, n)
    return np.einsum(",".join("".join(letters[x] for x in s) for s in subs) + "->" + out, *tensors)
