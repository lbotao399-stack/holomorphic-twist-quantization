#!/usr/bin/env python3
"""Complete internal-colour sum for cubic marked bubbles in the adjoint engine.

Unlike the original single colour routing, both internal lines range over the
entire matrix-unit basis of gl(2), with the trace-dual basis on the other end.
The central generator decouples from commutator vertices, so this includes the
full sl(2) adjoint result.  Pure gauge and gauge-matter vertices are kept
separate, and the matter result is split by its external representation type.

This is a finite certificate for the three quadratic colour structures of
gauge/matter cubic bubbles, not a statement about arbitrary composite sources,
quartic graphs, higher-loop colour tensors, or a complete interacting
normalization map to the manuscript.
"""
import importlib.util
import itertools
import json
from pathlib import Path
import sys

import sympy as sp


def reference_colour_factors():
    """Nonzero evaluations of all three universal quadratic colour tensors."""
    basis = []
    for a, b in itertools.product(range(2), repeat=2):
        E = sp.zeros(2)
        E[a, b] = 1
        basis.append(E)
    E01, E10 = basis[1], basis[2]

    def comm(A, B):
        return A * B - B * A

    def adjoint(A):
        return sp.Matrix.hstack(*[sp.Matrix(list(comm(A, E))) for E in basis])

    # The vector and matter adjoint traces are deliberately evaluated
    # separately: cancellations between those two graph sectors are excluded.
    pure_gauge = sp.trace(adjoint(E01) * adjoint(E10))
    closed_matter = sp.trace(adjoint(E01) * adjoint(E10))
    variables = sp.symbols("x00 x01 x10 x11")
    X = sp.Matrix(2, 2, variables)
    casimir = sum((comm(E, comm(E.T, X)) for E in basis), sp.zeros(2))
    assert casimir == 4 * X - 2 * sp.trace(X) * sp.eye(2)
    open_matter = sp.trace(E10 * casimir.subs(dict(zip(variables, list(E01)))) )
    assert (pure_gauge, closed_matter, open_matter) == (4, 4, 4)
    return {"pure_gauge_adjoint_trace": int(pure_gauge),
            "closed_matter_adjoint_trace": int(closed_matter),
            "open_matter_casimir_component": int(open_matter),
            "casimir_identity": "sum_ab [E_ab,[E_ba,X]] = 4 X - 2 tr(X) 1_2",
            "casimir_identity_exact": True}


colour_factors = reference_colour_factors()

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("homotopy_bridge", ROOT / "stage22/homotopy-bridge-check.py")
bridge = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bridge)
sys.path.insert(0, str(ROOT / "stage12"))
import phys

t = sp.Symbol("t")
chiral, _ = bridge.chiral_family(t)
chiral = {k: v.subs(t, phys.BASE[8]) if isinstance(v, sp.MatrixBase) else v
          for k, v in chiral.items()}
ds = {"chiral": chiral, "vector": phys.split_data("vector")}
cp, ok = phys.solve_couplings()
assert ok
md = phys.SymModes(False)
S = md.S
triple, opposite = ["-k1", "k2", "p1"], ["k1", "-k2", "-p1"]
edges = {e: phys.edge_space(md, e) for e in (1, 2)}
contractions = {}
for e in (1, 2):
    for key in ("hp", "GH", "G0"):
        T, _ = md.lifted(ds, key, [f"k{e}", f"-k{e}"])
        contractions[e, key] = S.derivation(T, 1)


def vertices(modes):
    md.active = list(modes) + [md.negof[m] for m in modes]
    dat = phys.build(md)
    wanted = sorted(md.idx[m] for m in modes)
    out = {}
    for name, terms, coefficients in (("pure_gauge", dat["Tv"], cp["gauge"]),
                                      ("gauge_matter", dat["G"], cp["matter"])):
        V = S.add(*[S.scale(c, terms[k]) for k, c in coefficients.items()])
        V = phys.gauge_fix(S, V, dat["Psi"])
        out[name] = phys.to_poly({m: c for m, c in V.items()
                                 if sorted(g // phys.NP for g in m) == wanted})
    md.active = list(md.modes)
    return out


external_modes = {md.idx["p1"], md.idx["-p1"]}
vector_coordinates = set(dict(phys.BLOCKS)["vector"])
totals = {(sector, marked, key): {} for sector in ("pure_gauge", "closed_matter", "open_matter")
          for marked in (1, 2) for key in ("hp", "GH", "G0")}
input_counts = {"pure_gauge": 0, "gauge_matter": 0}
active_routes = set()
for a, b, c, d in itertools.product(range(2), repeat=4):
    md.colour.update({"k1": (a, b), "-k1": (b, a),
                      "k2": (c, d), "-k2": (d, c),
                      "p1": (0, 1), "-p1": (1, 0)})
    left, right = vertices(triple), vertices(opposite)
    for sector in ("pure_gauge", "gauge_matter"):
        input_counts[sector] += len(left[sector]) + len(right[sector])
        if not left[sector] or not right[sector]:
            continue
        active_routes.add((a, b, c, d))
        for marked, other in ((1, 2), (2, 1)):
            heat = phys.cross_bracket(S, edges[marked], left[sector], right[sector])
            for key in ("hp", "GH", "G0"):
                out = phys.self_propagator(S, edges[other], contractions[other, key], heat)
                out = {m: v for m, v in out.items() if v and all(g // phys.NP in external_modes for g in m)}
                if sector == "pure_gauge":
                    assert all(all(g % phys.NP in vector_coordinates for g in m) for m in out)
                    totals[sector, marked, key] = S.add(totals[sector, marked, key], out)
                else:
                    closed, opened = {}, {}
                    for m, v in out.items():
                        number = sum(g % phys.NP in vector_coordinates for g in m)
                        assert number in (0, 2)
                        (closed if number == 2 else opened)[m] = v
                    totals["closed_matter", marked, key] = S.add(totals["closed_matter", marked, key], closed)
                    totals["open_matter", marked, key] = S.add(totals["open_matter", marked, key], opened)
    print("colour route", (a, b, c, d), "done", flush=True)

result = {"colour_basis": "all four E_ab in gl(2), inverse trace pairing E_ab/E_ba",
          "nonzero_reference_factors": colour_factors,
          "external_colours": "E_01 and E_10",
          "internal_colour_assignments": 16,
          "active_colour_assignments": len(active_routes),
          "input_vertex_monomials": input_counts,
          "independent_variables": "eight momenta and chiral homotopy parameter t",
          "structures": {"pure_gauge": "f_ACD f_B^CD",
                         "closed_matter": "tr_R(t_A t_B)",
                         "open_matter": "kappa^AB (t_A t_B)^I_J"},
          "channels": {}}
for (sector, marked, key), polynomial in totals.items():
    record = {"zero": not polynomial, "field_monomials": len(polynomial),
              "momentum_terms": sum(len(v.t) for v in polynomial.values())}
    if polynomial:
        record["first_term"] = {"fields": str(next(iter(polynomial))),
                                "coefficient": str(next(iter(polynomial.values())))}
    result["channels"][f"{sector}: marked={marked}, kernel={key}"] = record
    print(sector, marked, key, record, flush=True)
result["all_split_channels_zero"] = all(not polynomial for (sector, marked, key), polynomial in totals.items()
                                        if key != "G0")
result["nonzero_standard_channels"] = sum(bool(polynomial) for (sector, marked, key), polynomial in totals.items()
                                           if key == "G0")
output = ROOT / "stage22/colour-bubble-check.json"
output.write_text(json.dumps(result, indent=2) + "\n")
assert result["all_split_channels_zero"]
assert result["nonzero_standard_channels"] == 6
