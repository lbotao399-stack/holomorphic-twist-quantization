#!/usr/bin/env python3
"""Stage 24 (s_2): the classical differential Q_0 on the letters, from the manuscript action.

Q_0 X = pi x pi of the tree-level bracket of the letter iota(X) (mode -p0, momentum p1 + p2) with the cubic vertices
(modes p0, p1, p2), contracted on the pair (-p0, p0) with the same bracket the engine uses for the marked edge
(physical_heat).  gl(3) colour, X_{02} -> E_{01}(p1) E'_{12}(p2).  Outputs projected to letters on holomorphic legs,
with the Psi output normalization of q1_analyze (OUT_NORM).  Both orders of the bracket are recorded.
Writes stage24/s2_q0_letters.json
"""
from pathlib import Path
import json, sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage24"))
import q1_pairs as QP
import q1_density_analyze as QDA
MK, MC, Exact = QP.MK, QP.MC, QP.Exact


def main():
    md = QP.PairModes()
    S = md.S
    sel = {md.idx["p0"], md.idx["-p0"]}
    edge = MC.Space(S.par, [(f, a) for f, a in S.pairs if f // MC.NP in sel])
    md.colour.update({"-p0": (0, 2), "p0": (2, 0), "p1": (0, 1), "-p1": (1, 0), "p2": (1, 2), "-p2": (2, 1)})
    V = md.vertex(["p0", "p1", "p2"])
    proj = QP.projector(md)
    out = {}
    for X in ("c", "b", "g", "be"):
        L = md.letter(X, "-p0", "")
        res = {}
        for order, (left, right) in (("{X, I}", (L, V)), ("{I, X}", (V, L))):
            br = S.clean(proj(MC.physical_heat(md, edge, left, right)))
            cls = QDA.hol_class(QP.show(md, br))
            res[order] = {f"{a} {b}": str(sp.factor(v)) for (a, b), v in cls.items()}
        out[X] = res
        print(X, res)
    json.dump(out, open(ROOT / "stage24" / "s2_q0_letters.json", "w"), indent=1)


if __name__ == "__main__":
    main()
