#!/usr/bin/env python3
"""Complex representation and open colour indices: the sigma-dependent graphs of op_sigma.py / s0ct_sigma.py rerun
with the colour embedding of ../complex_rep/cr_engine.py.

Embedding (cr_engine docstring; CME checked there): gl(3) double lines, vector multiplet on the gauge block (i, j < 2),
chiral multiplet on the other entries: the general N=1 theory of g = gl(2) with R = 2 + 2bar + 1, W = y S Qt.Q + y S^3/3.
A component X_{ab} of a field is the generator at a mode of colour (a, b).  The invariant pairing of the doublets is
sum_i phibar_{i2} psihat_{2i}; we write
    O_I^J := phibar_{I2} psihat_{2J}       (I, J in {0, 1}),     sum_I O_I^I = its trace (the doublet part of Konishi),
so phibar_I = phibar_{I2} and psihat^J = psihat_{2J} carry conjugate doublet indices, as phibar_I psihat_+^J of the
article (sec4_diagrams.tex, O_Kon,I^J).

Modes
  traced:   python3 cr_sigma.py op X dX Y dY fund|singlet         (tr(X Y), one external colour component)
  open:     python3 cr_sigma.py op|s0 g - be - open I J K L        (O_I^J, outputs phibar_{K2}(p1) psihat_{2L}(p2))
            python3 cr_sigma.py op|s0 g - be - opengauge I J C1 C2 E1 E2  (outputs at gauge colours C, E)
Writes out/opsig_<pair>_matter_<suffix>.json, out/s0sig_<pair>_matter_<suffix>.json.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "complex_rep"))
import op_sigma as OS            # noqa: E402  (imports sigma_engine and ol_engine first)
import s0ct_sigma as S0          # noqa: E402
import cr_engine as CE           # noqa: E402

CE.configure(2, 3)


class CROpModes(CE.BlockMixin, OS.OpModes):
    """op_sigma modes with the field filter of the complex-representation embedding"""


EXT = {"fund": {"p1": (0, 2), "p2": (2, 0), "p0": (0, 0)},
       "singlet": {"p1": (2, 2), "p2": (2, 2), "p0": (2, 2)}}

if __name__ == "__main__":
    job, X, dX, Y, dY, rep = sys.argv[1:7]
    dX = "" if dX == "-" else dX
    dY = "" if dY == "-" else dY
    rest = [int(x) for x in sys.argv[7:]]
    open_op = None
    if rep == "open":
        I, J, K, L = rest
        open_op = ((I, 2), (2, J))
        ext = {"p1": (K, 2), "p2": (2, L), "p0": (K, L)}
        suffix = f"_open{I}{J}_out{K}{L}"
    elif rep == "opengauge":
        I, J, c1, c2, e1, e2 = rest
        open_op = ((I, 2), (2, J))
        ext = {"p1": (c1, c2), "p2": (e1, e2), "p0": (c1, e2)}
        suffix = f"_open{I}{J}_gauge{c1}{c2}{e1}{e2}"
    else:
        ext = EXT[rep]
        suffix = f"_u2{rep}"
    if job == "op":
        OS.run(X, dX, Y, dY, "matter", ncol=3, ext_colours=ext, modes_cls=CROpModes, tag_suffix=suffix,
               units=f"1/(16 pi^2); gl(2) with R = 2 + 2bar + 1 in gl(3) (cr_engine); external colours {ext}; "
                     f"operator {'tr(X Y)' if open_op is None else f'X_{open_op[0]} Y_{open_op[1]}'}",
               open_op=open_op)
    else:
        S0.run(X, dX, Y, dY, "matter", ncol=3, ext_colours=ext, modes_cls=CROpModes, open_op=open_op,
               tag_suffix=suffix)
