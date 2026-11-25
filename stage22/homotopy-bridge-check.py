#!/usr/bin/env python3
"""Symbolic change of the existing chiral contraction, without rescaling fields.

The repository's internal coordinates are kept fixed throughout.  The parameter
t is the coefficient of psi1 in h*d0(psi1).  The engine's Moore--Penrose
contraction is t=1/2.  Matching the manuscript's displayed d0 and h forces
t=2/3 after any diagonal canonical convention map that matches d0.

This does not by itself construct that full convention map for the interacting
gauge theory.  Its purpose is to test whether the finite diagram identities
depend on this particular contraction choice.
"""
import argparse
import json
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
for sub in ("stage1", "stage2", "stage3"):
    sys.path.insert(0, str(ROOT / sub))
from setup3 import split_data, ex, QSQ
from split import WV, NEG


def zero(matrix):
    return all(sp.expand(x) == 0 for x in matrix)


def chiral_family(t):
    """Full polynomial HPL, retaining the original minimal-coordinate basis."""
    d = split_data("chiral")
    old = {k: v for k, v in d.items()}
    n, M, Mc = d["n"], d["M"], d["Mc"]
    eta = ex(M - Mc)
    h = d["h"].copy()
    h[1, 3] = -t          # h F: psi1 component
    h[15, 3] = 1 - t     # h F: Fb^+ component
    h[11, 7] = 1 - t     # h Fb
    h[11, 9] = t         # h psi1^+
    pi0 = ex(sp.eye(n) - Mc * h - h * Mc)
    iota = ex(pi0 * old["iota"])
    pi = ex(old["pi"] * pi0)
    assert zero(pi * iota - sp.eye(8))
    assert zero(iota * pi - pi0)
    A, term, number = sp.zeros(n), eta, 0
    while not zero(term):
        A = ex(A + term)
        term = ex(-eta * h * term)
        number += 1
        assert number < 8
    hp = ex(h - h * A * h)
    iotap = ex((sp.eye(n) - h * A) * iota)
    pip = ex(pi * (sp.eye(n) - A * h))
    Pi = ex(iotap * pip)
    DH = ex(pi * A * iota)
    a = ex(pip * d["G0"] * iotap)
    GH = ex(iotap * a * pip)
    d.update(h=h, hp=hp, pi0=pi0, iota=iota, pi=pi, A=A,
             iotap=iotap, pip=pip, Pi=Pi, DH=DH, a=a, GH=GH,
             Gsplit=ex(GH + QSQ * hp), nterms=number)
    Om = d["Om"]
    parity = sp.diag(*[(-1) ** p for p in d["par"]])
    OmH = ex(iotap.T * Om * iotap.subs(NEG, simultaneous=True))
    if isinstance(t, sp.Symbol):
        dPi = Pi.diff(t)
        generator = ex(dPi * old["Pi"] - old["Pi"] * dPi)
        comparison = ex(sp.eye(n) + (t - sp.Rational(1, 2)) * generator)
        comparison_inverse = ex(sp.eye(n) - (t - sp.Rational(1, 2)) * generator)
        comparison_checks = {
            "projector_linear_in_t": zero(Pi.diff(t, 2)),
            "canonical_comparison_generator_square_zero": zero(generator * generator),
            "canonical_comparison_commutes_with_full_M": zero(M * comparison - comparison * M),
            "canonical_comparison_is_BV_symplectic": zero(comparison.T * Om * comparison.subs(NEG, simultaneous=True) - Om),
            "canonical_comparison_intertwines_h": zero(comparison * old["hp"] - hp * comparison),
            "canonical_comparison_intertwines_inclusion": zero(comparison * old["iotap"] - iotap),
            "canonical_comparison_intertwines_projection": zero(pip * comparison - old["pip"]),
            "canonical_comparison_intertwines_gauge": zero(comparison * old["Gsplit"] - d["Gsplit"] * comparison),
            "canonical_comparison_inverse": zero(comparison * comparison_inverse - sp.eye(n)),
        }
        d.update(comparison_generator=generator, comparison=comparison,
                 comparison_inverse=comparison_inverse)
    else:
        comparison_checks = {}
    checks = {
        "polynomial_HPL_terminates": number,
        "h_unchanged_by_momentum_HPL": zero(hp - h),
        "homotopy_square_zero": zero(hp * hp),
        "SDR_identity": zero(M * hp + hp * M - sp.eye(n) + Pi),
        "annihilation_side_conditions": zero(hp * iotap) and zero(pip * hp),
        "projector_identity": zero(Pi * Pi - Pi),
        "minimal_coordinates_retract": zero(pip * iotap - sp.eye(8)),
        "minimal_differential_unchanged": zero(DH - old["DH"]),
        "minimal_gauge_unchanged": zero(a - old["a"]),
        "minimal_BV_pairing_unchanged": zero(OmH - old["OmH"]),
        "h_BV_self_adjoint": zero(hp.T * Om + parity * Om * hp.subs(NEG, simultaneous=True)),
        "projector_BV_self_adjoint": zero(Pi.T * Om - Om * Pi.subs(NEG, simultaneous=True)),
        "split_gauge_square_zero": zero(d["Gsplit"] * d["Gsplit"]),
        "split_gauge_Laplacian": zero(M * d["Gsplit"] + d["Gsplit"] * M - QSQ * sp.eye(n)),
        "original_h_at_one_half": zero(hp.subs(t, sp.Rational(1, 2)) - old["hp"])
            if isinstance(t, sp.Symbol) else None,
    }
    checks.update(comparison_checks)
    assert all(value for value in checks.values() if isinstance(value, bool)), checks
    return d, checks


def vertex_family_checks(flavours, chiral, t):
    sys.path.insert(0, str(ROOT / ("stage12" if flavours == 1 else "stage21")))
    import phys
    # The bubble uses q and p1, and never p2.  Keep t as a ninth independent
    # polynomial variable by storing it in the unused c0 slot of the existing
    # exact ring.  Assert below that the actual vertex uses no c slot.
    variable = phys.BASE[8]
    chiral = {k: v.subs(t, variable) if isinstance(v, sp.MatrixBase) else v
              for k, v in chiral.items()}
    ds = {name: split_data("vector") if name == "vector" else dict(chiral)
          for name, _ in phys.BLOCKS}
    A_TYPE = {"vector": [1, 4, 5, 7], "chiral": [0, 1, 2, 4]}
    for name, data in ds.items():
        mask = sp.zeros(8)
        for i in A_TYPE["vector" if name == "vector" else "chiral"]:
            mask[i, i] = 1
        data["PiA"] = ex(data["iotap"] * mask * data["pip"])
        data["PiB"] = ex(data["iotap"] * (sp.eye(8) - mask) * data["pip"])
    cp, solved = phys.solve_couplings()
    assert solved
    md = phys.SymModes(False)
    S = md.S
    result = {"flavours": flavours, "polynomial_variables": 12,
              "momenta": [str(x) for x in phys.SV[0] + phys.SV[1]],
              "homotopy_parameter": "t (stored in unused exact-ring c0 slot)",
              "independent_vertex_markers": "gauge-matter, Wbar, W (unused c1,c2,c3 slots)",
              "scope": "unchanged colour-ordered cubic adjoint vertex; vector splitting unchanged"}
    one = phys.Poly.const(1)
    projectors = {}

    def project(key, modes, polynomial):
        cache = key, tuple(modes)
        if cache not in projectors:
            U = {g: {g: one} for g in range(S.n)}
            T, zeros = md.lifted(ds, key, modes)
            U.update(T)
            for g in zeros:
                U[g] = {}
            projectors[cache] = S.automorphism(U)
        return projectors[cache](polynomial)

    def check(label, polynomial):
        polynomial = {m: c for m, c in polynomial.items() if c}
        result[label] = {"zero": not polynomial, "field_monomials": len(polynomial),
                         "polynomial_terms": sum(len(c.t) if isinstance(c, phys.Poly) else 1
                                                 for c in polynomial.values())}
        if polynomial:
            result[label]["first_coefficient"] = repr(next(iter(polynomial.values())))
        print(label, result[label], flush=True)

    triple, opposite = ["-k1", "k2", "p1"], ["k1", "-k2", "-p1"]
    vertices = {}
    for y, ybar, label in ((0, 0, "gauge-matter"), (0, 1, "Wbar"), (1, 0, "W")):
        V = phys.to_poly(md.vertex(triple, cp, y, ybar))
        if label != "gauge-matter":
            V = S.sub(V, gauge_unmarked)
        assert all(not any(e[8:]) for c in V.values() for e in c.t)
        marker = {"gauge-matter": phys.PV[2][1], "Wbar": phys.PV[2][2], "W": phys.PV[2][3]}[label]
        if label == "gauge-matter":
            gauge_unmarked = V
        vertices[label] = S.scale(marker, V)
        result[label + " terms"] = len(V)

    for label in ("gauge-matter", "Wbar"):
        V = vertices[label]
        Vhol = project("Pi", triple, V)
        result[label + " projected_vertex_nonzero"] = bool(Vhol)
        one_B_nonzero = []
        for i, mode in enumerate(triple):
            VB = project("PiB", [mode], V)
            others = [m for m in triple if m != mode]
            check(f"{label}: B2 slot {i}", S.sub(VB, project("Pi", others, VB)))
            one_B_nonzero.append(bool(project("PiB", [mode], Vhol)))
        if label == "gauge-matter":
            assert any(one_B_nonzero), "vacuous B-projection"
            result["nonzero_one_B_controls"] = one_B_nonzero
        for i in range(3):
            for j in range(i + 1, 3):
                check(f"{label}: B1 slots {i},{j}",
                      project("PiB", [triple[i], triple[j]], Vhol))
        if label == "Wbar":
            for i, mode in enumerate(triple):
                check(f"Wbar: no B slot {i}", project("PiB", [mode], Vhol))

    full_vertex = S.add(*vertices.values())
    differential = S.derivation(md.lifted(ds, "M_tw", triple)[0], 1)
    check("full cubic CME", differential(full_vertex))
    V = S.add(vertices["gauge-matter"], vertices["Wbar"])
    gauge_opposite = phys.to_poly(md.vertex(opposite, cp, 0, 0))
    bar_opposite = S.sub(phys.to_poly(md.vertex(opposite, cp, 0, 1)), gauge_opposite)
    Vopp = S.add(S.scale(phys.PV[2][1], gauge_opposite), S.scale(phys.PV[2][2], bar_opposite))
    edges = {e: phys.edge_space(md, e) for e in (1, 2)}
    for marked, other in ((1, 2), (2, 1)):
        heat = phys.cross_bracket(S, edges[marked], V, Vopp)
        for key, label in (("hp", "contact"), ("GH", "holomorphic"), ("G0", "standard")):
            T, _ = md.lifted(ds, key, [f"k{other}", f"-k{other}"])
            out = phys.self_propagator(S, edges[other], S.derivation(T, 1), heat)
            external = {md.idx["p1"], md.idx["-p1"]}
            out = {m: c for m, c in out.items() if c and all(g // phys.NP in external for g in m)}
            if label == "standard":
                assert out
                result[f"marked {marked}: nonzero standard control"] = len(out)
            else:
                check(f"marked {marked}: {label} bubble", out)
    result["all_zero_identities_pass"] = all(v["zero"] for v in result.values()
                                              if isinstance(v, dict) and "zero" in v)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--flavours", type=int, choices=(1, 3), default=1)
    parser.add_argument("--free-only", action="store_true")
    args = parser.parse_args()
    t = sp.Symbol("t")
    chiral, free_checks = chiral_family(t)
    result = {"free_family": free_checks,
              "homotopy_parameter": "t; engine=1/2, manuscript chiral diagonal=2/3",
              "coordinates": "unchanged engine coordinates"}
    print(json.dumps(result, indent=2), flush=True)
    if not args.free_only:
        result["cubic_family"] = vertex_family_checks(args.flavours, chiral, t)
    output = ROOT / "stage22" / f"homotopy-bridge-{args.flavours}.json"
    output.write_text(json.dumps(result, indent=2) + "\n")
    if not args.free_only:
        assert result["cubic_family"]["all_zero_identities_pass"], "a finite cubic identity depends on the homotopy; inspect the polynomial residual"


if __name__ == "__main__":
    main()
