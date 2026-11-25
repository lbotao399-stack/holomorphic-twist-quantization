"""Stage 16: direct one-loop graphs of the ORIGINAL (physical) theory with derivatives on the letters.

Uses the engine of stage 12 (full physical theory, dynamical gauge multiplet, all fields in the loop,
cutoff, marked edge).  For every ordered pair of letters and every pattern of holomorphic derivatives
of total order `order` on the two letters, the class of the physical triangle (two external legs) is
compared with the holomorphic triangle in the same engine and with the segment formula of Theorem 8.1.
Stage 12 did this for orders 0, 1, 2; this script does higher orders.
"""
import sys, os, json, itertools, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "stage12"))
import entries
from entries import *
OUTDIR = os.path.dirname(os.path.abspath(__file__))        # after the star import, which rebinds HERE

order = int(sys.argv[1]) if len(sys.argv) > 1 else 3
pats = []
for nx in range(order + 1):
    for dX in itertools.combinations_with_replacement((0, 1), nx):
        for dY in itertools.combinations_with_replacement((0, 1), order - nx):
            pats.append((dX, dY))
entries.DERIVS = pats
log = {"derivative order": order, "number of derivative patterns": len(pats)}
ok_all, t0, rows = True, time.time(), {}
for pair in itertools.product(entries.LETTERS, repeat=2):
    r = entries.deriv_entry(pair)
    rows[r["pair"]] = {"physical = holomorphic": r["physical = holomorphic"], "holomorphic = segment formula": r["holomorphic = Theorem 22"],
                       "no log(3/2) in the class": r["no log(3/2)"], "seconds": r["seconds"]}
    ok_all = ok_all and r["physical = holomorphic"] and r["holomorphic = Theorem 22"]
    print(r["pair"], rows[r["pair"]], flush=True)
log["pairs"] = rows
log[f"all sixteen pairs, all {len(pats)} patterns of order {order}: physical triangle = holomorphic triangle = segment formula"] = bool(ok_all)
print(list(log.items())[-1])
json.dump(log, open(os.path.join(OUTDIR, f"phys_deriv_direct_order{order}.json"), "w"), indent=1, default=str)
