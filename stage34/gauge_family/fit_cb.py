import json, sympy as sp
import sigma_engine as SE
from sigma_engine import E, Exact, OUT
from op_sigma import OpModes, MODES
from analysis_sigma import parse, contact, PARTS
import holo_exact as HX
import opbasis as OB
md = OpModes(MODES); S = md.S
O = md.operator("c","","b","","p1","p2"); O = S.mul({(md.eta,): Exact.const(1)}, O)
dl = json.load(open(OUT/"opsig_c_b_matter.json"))
hs = HX.HoloSolver(md, ["p1","p2"])
V = lambda a, m: OB.Vplus(a)
dc = lambda a, m: [("c", OB.dplus(md, m, a))]
lb = lambda a, m: [("bar_lambda_dot+" if a == 0 else "bar_lambda_dot-", 1)]
def divV(m):
    return [(n, c * OB.dplus(md, m, ad2)) for ad, sgn, ad2 in ((0, 1, 1), (1, -1, 0)) for (n, c) in [(nn, sgn * cc) for nn, cc in OB.Vplus(ad)]]
# scalar (d^adot V_+adot)(m) c(m') with both attachments
def divV_c():
    out = {}
    for m1, m2 in (("p1","p2"),("p2","p1")):
        for n, cf in divV(m1):
            p = OB.mono(md, [(n, m1), ("c", m2)], cf)
            out = S.add(out, S.mul({(md.eta,): Exact.const(1)}, p))
    return S.clean(out)
basis = [("tr(V_+adot d_+^adot c)", OB.sym2(md, V, dc, eta=True)),
         ("tr((d_+^adot V_+adot) c)", divV_c()),
         ("tr(V_+adot lbar^adot)", OB.sym2(md, V, lb, eta=True))]
for part in PARTS:
    v = parse(md, dl["delta_cut_finite[all]"], part=part)
    if not v: continue
    U, cls, ok = hs.primitive(v)
    print(part, 'delta s1 swap-symmetric:', not S.clean(S.sub(OB.swap(md, v), v)))
    U = OB.symmetrize(md, U)
    print(part, 'symmetrized U still a primitive:', not S.clean(S.sub(hs.M(U), v)))
    vals, resid = OB.fit(md, U, basis)
    print(part, 'fit', {k: str(x).replace('unused','sigma') for k, x in (vals or {}).items()}, 'residual terms', len(resid))
    for m, c in resid.items(): print('    resid', md.describe(m), sp.factor(c.sym()))
