"""Stage 20: the chiral superpotential terms are exact for the linear twisted differential:
   (F phi phi + phi psi psi terms with the couplings solved from the master equation) = - Q_lin tr(psi_1 phi phi),
checked on the numeric colour-ordered modes of Stage 12's coupling solver."""
import sys, os, json
HERE20 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE20, "..", "stage12"))
from phys import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))
cp, ok = solve_couplings()
P, K = (Fr(1, 2), Fr(1, 3), Fr(-1, 5), Fr(2, 7)), (Fr(2, 3), Fr(-1, 4), Fr(3, 5), Fr(1, 7))
Lm = tuple(a + b for a, b in zip(P, K))
col3 = {P: (1, 2), K: (2, 3), neg(Lm): (3, 1), neg(P): (2, 1), neg(K): (3, 2), Lm: (1, 3)}
md = Modes(col3, NP, PARP, NFP); S = md.S
dat = build(md)
W = S.add(S.scale(cp["chiral"]["F phi phi"], dat["U"]["F phi phi"]), S.scale(cp["chiral"]["phi psi psi"], dat["U"]["phi psi psi"]))
Lam = trace(S, md.field(13) * (md.field(12) * md.field(12)))
QL = bracket(S, dat["S2"], Lam)
diff = {m: c for m, c in S.add(QL, W).items() if c}
log = {"W terms": len(W), "Q_lin(tr psi1 phi phi) terms": len(QL), "W + Q_lin(tr psi1 phi phi) = 0": not diff}
print(log)
json.dump(log, open(os.path.join(OUTDIR, "w_exact.json"), "w"), indent=1)
