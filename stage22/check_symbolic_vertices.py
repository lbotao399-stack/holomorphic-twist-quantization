"""Exact polynomial checks for the split-gauge cubic vertices and marked bubble.

Run separately for the two engines:
    python stage22/check_symbolic_vertices.py --flavours 1
    python stage22/check_symbolic_vertices.py --flavours 3

Unlike the stage18/21 rational-momentum probes, all eight independent components
of the external and loop momenta remain polynomial variables. No integration,
random sampling, floating point, or on-shell momentum restriction is used.

Scope: the existing colour-ordered adjoint engines, their cubic vertices, and
the displayed colour routing. This is not a certificate for arbitrary matter
representations, quartic vertices, composite sources, or all colour tensors.
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--flavours", type=int, choices=(1, 3), required=True)
parser.add_argument("--output", type=Path)
args = parser.parse_args()
sys.path.insert(0, str(ROOT / ("stage12" if args.flavours == 1 else "stage21")))
import phys
import sympy as sp


def clean(poly):
    return {m: c for m, c in poly.items() if c}


def coefficient_count(poly):
    return sum(len(c.t) if isinstance(c, phys.Poly) else 1 for c in poly.values())


def check_zero(label, polynomial):
    polynomial = clean(polynomial)
    result[label] = {"zero": not polynomial,
                     "field_monomials": len(polynomial),
                     "momentum_coefficients": coefficient_count(polynomial)}
    if polynomial:
        result[label]["first_nonzero_coefficient"] = repr(next(iter(polynomial.values())))
    print(label, result[label], flush=True)
    return not polynomial


cp, coupling_probe = phys.solve_couplings()
assert coupling_probe, "upstream coefficient determination failed"
md = phys.SymModes(False)
S = md.S
ds = {name: phys.split_data("vector" if name == "vector" else "chiral")
      for name, _ in phys.BLOCKS}
A_TYPE = {"vector": [1, 4, 5, 7], "chiral": [0, 1, 2, 4]}
for name, data in ds.items():
    mask = sp.zeros(8)
    for i in A_TYPE["vector" if name == "vector" else "chiral"]:
        mask[i, i] = 1
    data["PiA"] = (data["iotap"] * mask * data["pip"]).applyfunc(sp.expand)
    data["PiB"] = (data["iotap"] * (sp.eye(8) - mask) * data["pip"]).applyfunc(sp.expand)

result = {
    "flavours": args.flavours,
    "coordinates_per_mode": phys.NP,
    "arithmetic": "Gaussian rationals and exact multivariate polynomials",
    "independent_momenta": [str(x) for x in phys.SV[0] + phys.SV[1]],
    "momentum_constraint": "(-q)+(q-p1)+p1=0",
    "colour_routing": "upstream SymModes colour-ordered triangle and reverse",
    "scope": "cubic adjoint benchmark only; no arbitrary-representation or quartic claim",
    "formal_coupling_markers": "c0 multiplies gauge/matter vertices, c1 multiplies Wbar; neither is a momentum in this routing",
}
one = phys.Poly.const(1)
projectors = {}


def project(key, modes, polynomial):
    cache = (key, tuple(modes))
    if cache not in projectors:
        U = {g: {g: one} for g in range(S.n)}
        T, zero = md.lifted(ds, key, modes)
        U.update(T)
        for g in zero:
            U[g] = {}
        projectors[cache] = S.automorphism(U)
    return projectors[cache](polynomial)


triple = ["-k1", "k2", "p1"]
opposite = ["k1", "-k2", "-p1"]
vertices = {}
for ga, gb, label in ((0, 0, "gauge-matter"), (0, 1, "Wbar"), (1, 0, "W")):
    V = phys.to_poly(md.vertex(triple, cp, ga, gb))
    if label != "gauge-matter":
        V = S.sub(V, vertices["gauge-matter"])
    vertices[label] = V
    result[label + " vertex_terms"] = len(V)
    print(label, "vertex terms", len(V), flush=True)
    T, _ = md.lifted(ds, "M_tw", triple)
    check_zero(label + ": symbolic cubic CME", S.derivation(T, 1)(V))

for label in ("gauge-matter", "Wbar"):
    V = vertices[label]
    for i, mode in enumerate(triple):
        VB = project("PiB", [mode], V)
        others = [m for m in triple if m != mode]
        check_zero(f"{label}: B2, B leg {i}", S.sub(VB, project("Pi", others, VB)))
    Vhol = project("Pi", triple, V)
    if label == "gauge-matter":
        one_B = project("PiB", [triple[0]], Vhol)
        result["nonzero holomorphic and B-projection controls"] = {
            "holomorphic_terms": len(Vhol), "one_B_terms": len(one_B),
            "pass": bool(Vhol) and bool(one_B)}
        assert Vhol and one_B, "vacuous projection would invalidate the B-count checks"
    for i in range(3):
        for j in range(i + 1, 3):
            check_zero(f"{label}: B1, B legs {i},{j}",
                       project("PiB", [triple[i], triple[j]], Vhol))
    if label == "Wbar":
        for i, mode in enumerate(triple):
            check_zero(f"Wbar: zero B legs, slot {i}", project("PiB", [mode], Vhol))

# A marked bubble joins the two cubic vertices by k1 and k2, leaving p1 and
# -p1 completely unprojected. The exact polynomial is tested before integration.
V = S.add(S.scale(phys.PV[2][0], vertices["gauge-matter"]),
          S.scale(phys.PV[2][1], vertices["Wbar"]))
Vopp0 = phys.to_poly(md.vertex(opposite, cp, 0, 0))
VoppW = S.sub(phys.to_poly(md.vertex(opposite, cp, 0, 1)), Vopp0)
Vopp = S.add(S.scale(phys.PV[2][0], Vopp0), S.scale(phys.PV[2][1], VoppW))
edges = {e: phys.edge_space(md, e) for e in (1, 2)}
for marked, other in ((1, 2), (2, 1)):
    heat = phys.cross_bracket(S, edges[marked], V, Vopp)
    for key, label in (("hp", "contact"), ("GH", "holomorphic"), ("G0", "standard-control")):
        T, _ = md.lifted(ds, key, [f"k{other}", f"-k{other}"])
        DG = S.derivation(T, 1)
        out = phys.self_propagator(S, edges[other], DG, heat)
        ext = {md.idx["p1"], md.idx["-p1"]}
        out = clean({m: c for m, c in out.items() if all(g // phys.NP in ext for g in m)})
        if label == "standard-control":
            result[f"marked {marked}: standard control"] = {
                "nonzero": bool(out), "field_monomials": len(out),
                "momentum_coefficients": coefficient_count(out)}
            print(f"marked {marked}: standard control", result[f"marked {marked}: standard control"], flush=True)
        else:
            check_zero(f"marked {marked}: {label} bubble", out)

result["all_zero_identities_pass"] = all(v["zero"] for v in result.values()
                                          if isinstance(v, dict) and "zero" in v)
result["both_nonzero_controls_pass"] = all(result[f"marked {m}: standard control"]["nonzero"] for m in (1, 2))
output = args.output or ROOT / "stage22" / f"symbolic_vertices_{args.flavours}.json"
output.write_text(json.dumps(result, indent=2) + "\n")
assert result["all_zero_identities_pass"], "a symbolic structural identity failed; inspect output"
assert result["both_nonzero_controls_pass"], "the standard-gauge nonzero control failed"
