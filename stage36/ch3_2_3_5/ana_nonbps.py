#!/usr/bin/env python3
"""Ch3-5 (1): analysis of run_nonbps.py.  W_a = tr(phibar nabla_{-a} phi), O_a = s_0 W_a = -i sqrt2 tr(phibar nabla_{-a} psi_-),
adjoint chiral multiplet, order g^2, c = Phi^dd = 0.
 * per channel: number of graphs, the graphs with non-zero finite part (with their values), and the sums of the
   finite parts and of the poles;
 * J_L / R selection: s_1 W can populate (phibar, psi_-) [one p_-] and (lambdabar, V_-) [one p_-]; s_1 O has no
   allowed two-leg channel (checked: (phibar,F), (phibar,phibar), (lambdabar,lambdabar), (lambdabar,Psi) have no graph);
 * consequence: s_1(s_0 W) = -s_0(s_1 W) holds as 0 = 0 graph-sum by graph-sum.
-> out/nonbps_fit.json"""
import json, warnings
import sympy as sp
import lib36 as L
warnings.filterwarnings("ignore")
d = json.load(open(L.OUT / "nonbps_offshell.json"))


def clean(e):
    """exact form: rational, or sqrt(2) x rational (matter couplings carry sqrt 2)"""
    e = sp.expand(e)
    if e == 0:
        return 0
    r = sp.nsimplify(e, tolerance=1e-11, rational=True)
    if not r.free_symbols:
        return r
    if all(sp.Rational(c).q < 1000 for c in sp.Poly(r, *sorted(r.free_symbols, key=str)).coeffs() if c.is_Rational):
        return r
    e2 = sp.expand(e * float(sp.sqrt(2)))          # = sqrt2 * e, rational if e is rational/sqrt2
    r2 = sp.nsimplify(e2, tolerance=1e-10, rational=True)
    return sp.factor(r2) / sp.sqrt(2)


out = {}
for key, fam in sorted(d.items()):
    fin_tot, pole_tot, nz = {}, {}, {}
    for lab, ent in fam.items():
        for ck, v in ent.items():
            f, p = sp.sympify(v["fin"]), sp.sympify(v["pole"])
            fin_tot[ck] = sp.expand(fin_tot.get(ck, 0) + f)
            pole_tot[ck] = sp.expand(pole_tot.get(ck, 0) + p)
            if sp.expand(f) != 0:
                nz[lab] = str(clean(f))
    out[key] = dict(n_graphs=len(fam), n_nonzero_finite=len(nz), nonzero_finite_graphs=nz,
                    sum_finite={ck: str(clean(e)) for ck, e in fin_tot.items()},
                    sum_pole={ck: str(clean(e)) for ck, e in pole_tot.items()})
    print(key, "graphs:", len(fam), " non-zero finite:", len(nz), " sum finite:", [str(clean(e)) for e in fin_tot.values()],
          " sum pole:", [str(clean(e)) for e in pole_tot.values()])
json.dump(out, open(L.OUT / "nonbps_fit.json", "w"), indent=1)
