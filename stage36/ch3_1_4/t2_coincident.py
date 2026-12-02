"""Check 2 (Ch3-4 flag on prop:bmhv-matter-fullg): the order-g^2 class of the coincident operator
eta^{IB} phibar_I fhat_B (and of phibar_I fhat_B with open indices) from the DR densities at theta_1 = theta_2 = 0,
and the same from the heat-kernel side eq:all-16-general.  Adjoint control: eta = kappa (phibar_A fhat_B, A = B summed)."""
import json, sys
import numpy as np
import sympy as sp
import majmodel as MJ  # noqa
import ntaylor as NT
import ncell as NC
import majcompare as MC
import dpost as DP
NT.HERE = MC.HERE
X, Y, chans = NT.fams("P")["phib:P f"]
chans = NT.with_ghost_channels(chans)
dr = NC.dr_densities(sys.argv[1] if len(sys.argv) > 1 else "A", X, Y, chans)
hk = NC.hk_densities(X, Y, sorted({".".join("L" if f == "c" else f for f in c.split(".")) for c in chans}), ["P"])
R = MC.reps()["su3_adj"]
th0 = {s: 0 for s in list(DP.al) + list(DP.be)}
out = {}
for side, acc in (("DR", dr), ("HK", hk)):
    tot = {}
    for (bk, lk, cell), dens in acc.items():
        d = sp.expand(sp.sympify(dens).subs(th0))
        if d == 0:
            continue
        I = sp.integrate(sp.integrate(d, (NC.YW, 0, 1 - NC.YC)), (NC.YC, 0, 1)) if cell in ("T1", "T2") else d
        names = [n for n in "ABCD" if n in MC.net_names(bk)]
        T = MC.net_tensor(bk, R, names)
        # contract A (phibar index, adjoint rep) with B (fhat index): kappa = delta
        Tk = np.einsum("aa...->...", T) if names[:2] == ["A", "B"] else None
        for mono, cf in sp.Poly(I, *sorted(I.free_symbols, key=str)).terms() if I.free_symbols else [((), I)]:
            key = (str(lk), str(mono), str(sorted(I.free_symbols, key=str)))
            tot[key] = tot.get(key, 0) + complex(cf) * Tk
    mx = max((float(np.abs(v).max()) for v in tot.values()), default=0.0)
    out[side] = dict(max_abs_kappa_contracted=mx, terms=len(tot))
    print(side, "coincident kappa phibar_A fhat_A, order g^2, max |class coefficient| =", mx, flush=True)
json.dump(out, open("out/t2_coincident.json", "w"), indent=1)
