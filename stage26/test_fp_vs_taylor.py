"""FP engine at derivative order 0 against the Stage 25 Taylor engine, on the BPS sector (finite parts)."""
import sys
from pathlib import Path
import sympy as sp
sys.path.insert(0, str(Path(__file__).resolve().parent))
import dpost as DP
import analyze as AN
import run_fp as RF

cases = [("f", "f", "g2_LV", "ff", "g2_LV")]
if len(sys.argv) > 1:
    X, Y, ch, op, ch25 = sys.argv[1:6]
    cases = [(X, Y, ch, op, ch25)]
for X, Y, ch, op, ch25 in cases:
    data = DP.load(X, Y, ch)
    parts = ["E", "Delta0"] + (["E_xi2", "Delta0_xi2"] if "E_xi2" in data["results"] else [])
    fpv = DP.taylor(data, 0, parts)
    _, ref = AN.finite_bps(op, ch25)
    keys = set(fpv) | set(ref)
    ok = True
    for ck in keys:
        a = fpv.get(ck, 0)
        b = ref.get(ck, (0, 0))[0]
        d = sp.expand(a - b)
        print(ck, "FP == Taylor:", d == 0)
        if d != 0:
            ok = False
            print("   FP    :", sp.factor(a))
            print("   Taylor:", sp.factor(b))
    print(X, Y, ch, "ALL OK" if ok else "MISMATCH")
