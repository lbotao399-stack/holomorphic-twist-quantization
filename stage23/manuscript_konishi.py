#!/usr/bin/env python3
"""Direct source-action Konishi triangle pilot, with exact J/H integration.

No old-engine cubic coefficient or physical/holomorphic dictionary is imported.
The only reused Stage12 input is its closed Gaussian proper-time integration.
The operator is eta * bar_phi_I (psi_+^I+i sqrt(2) bar_F^{ddagger I}); eta is
an odd scalar source.  External gauge fields are restricted to c,bar_lambda,
which are precisely the fields with nonzero projection to the ghost letter.
This restriction and the soldering relation are checked from the physical
free matrices.  All internal fields of the matter multiplet are retained.
The raw defect is a coefficient of the total twisted BV differential.  Its
ordinary ghost-number-one term is separated from the Noether contribution
induced after the displayed BRST representative correction.
"""
from pathlib import Path
import itertools
import os
import json
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage6"))
import ring
# The original ring's twelve slots now all carry momenta.  Add independent
# coupling slots, retaining the exact coefficient class unchanged.
# Append the optional spectator momentum after the original coupling slots.
# Configure before any nonzero polynomials (including GAUGE) are built.
_EXTRA_MOMENTUM = os.environ.get("PHYSICAL_BV_THREE_EXTERNAL_MOMENTA") == "1"
ring.BASE = sp.symbols("q0:4 b0:4 c0:4 g y ybar unused" + (" r0:4" if _EXTRA_MOMENTUM else ""))
ring.NV = len(ring.BASE)
import manuscript_cubic as MC
MC.GAUGE, MC.W, MC.WBAR = (MC.Exact.var(j) for j in (12, 13, 14))
from manuscript_exact import Exact, Poly, BASE, matrix_at
sys.path.insert(0, str(ROOT / "stage12"))
import integrals as IN


class TriangleModes(MC.Modes):
    def __init__(self):
        positive = ["k1", "k2", "k3", "p1", "p2", "p0"]
        self.modes = positive + ["-" + m for m in positive]
        self.idx = {m: i for i, m in enumerate(self.modes)}
        q, b, c = [tuple(Poly.var(4 * j + i) for i in range(4)) for j in range(3)]
        qS, bS, cS = [tuple(BASE[4 * j:4 * j + 4]) for j in range(3)]
        self.mom = {"k1": q, "k2": tuple(x - y for x, y in zip(q, b)),
                    "k3": tuple(x - y - z for x, y, z in zip(q, b, c)),
                    "p1": b, "p2": c, "p0": tuple(-y - z for y, z in zip(b, c))}
        self.momS = {"k1": qS, "k2": tuple(x - y for x, y in zip(qS, bS)),
                     "k3": tuple(x - y - z for x, y, z in zip(qS, bS, cS)),
                     "p1": bS, "p2": cS, "p0": tuple(-y - z for y, z in zip(bS, cS))}
        self.colour = {m: (0, 0) for m in positive}
        self.negof = {}
        for m in positive:
            self.mom["-" + m] = tuple(-x for x in self.mom[m])
            self.momS["-" + m] = tuple(-x for x in self.momS[m])
            self.colour["-" + m] = self.colour[m][::-1]
            self.negof[m], self.negof["-" + m] = "-" + m, m
        pairs = [(self.idx[m] * MC.NP + f, self.idx[self.negof[m]] * MC.NP + MC.NF + f)
                 for m in self.modes for f in range(MC.NF)]
        self.eta = len(self.modes) * MC.NP
        self.S = MC.Space(MC.PARITY * len(self.modes) + [1], pairs)
        self.active = list(self.modes)

    def field(self, index):
        terms = []
        for mode in self.active:
            bare = mode.lstrip("-")
            if bare.startswith("k") and index not in MC.BLOCKS[1][1]:
                continue
            if bare.startswith("p") and index not in (6, 7, 9):
                continue
            terms.append((Exact.const(1), (self.idx[mode] * MC.NP + index,),
                          self.colour[mode], self.mom[mode]))
        return MC.CF(terms, MC.PARITY[index])

    def vertex(self, triple):
        self.active = list(triple) + [self.negof[m] for m in triple]
        output = MC.vertices(self, triple)["gauge_matter"]
        self.active = list(self.modes)
        return output

    def describe(self, monomial):
        return ["eta" if g == self.eta else MC.NAMES[g % MC.NP] + "(" + self.modes[g // MC.NP] + ")"
                for g in monomial]

    def operator(self, component="complete"):
        S = self.S
        eta = {(self.eta,): Exact.const(1)}
        out = {}
        # Both assignments of the two distinct source fields are included.
        for barred_mode, chiral_mode in (("-k3", "k1"), ("k1", "-k3")):
            bar = {(self.idx[barred_mode] * MC.NP + 16,): Exact.const(1)}
            hat = {}
            if component in ("psi", "complete"):
                hat[(self.idx[chiral_mode] * MC.NP + 13,)] = Exact.const(1)
            if component in ("antifield", "complete"):
                hat[(self.idx[chiral_mode] * MC.NP + 39,)] = Exact.const(sp.I * sp.sqrt(2))
            out = S.add(out, S.mul(eta, S.mul(bar, hat)))
        return out


def cross_propagator(md, edge, DG, left, right):
    if not left or not right:
        return {}
    eleft = -1 if md.S.parity(left) else 1
    return md.S.add(md.S.scale(Exact.const(-sp.Rational(eleft, 2)), MC.bracket(edge, DG(left), right)),
                    md.S.scale(Exact.const(sp.Rational(1, 2)), MC.bracket(edge, left, DG(right))))


def triangle(md, edges, DG, operator, I1, I2):
    S = md.S
    T1P = cross_propagator(md, edges[1], DG[1], operator, I1)
    T1K = MC.physical_heat(md, edges[1], operator, I1)
    UPP = cross_propagator(md, edges[3], DG[3], T1P, I2)
    UKP = cross_propagator(md, edges[3], DG[3], T1K, I2)
    UPK = MC.physical_heat(md, edges[3], T1P, I2)
    return {1: MC.physical_propagator(md, edges[2], DG[2], UKP),
            2: S.scale(-1, edges[2].laplacian(1)(UPP)),
            3: MC.physical_propagator(md, edges[2], DG[2], UPK)}


class IntegralTable:
    def __init__(self):
        self.cache = {}
        self.divergent_cache = {}

    def gaussian(self, alpha, marked):
        if alpha not in self.cache:
            self.cache[alpha] = {m: (Exact.const(a), Exact.const(b))
                                 for m, (a, b) in IN.local_parts(alpha).items()}
        return self.cache[alpha][marked]

    def integrate(self, coefficient, marked):
        rational, logarithm = Exact(), Exact()
        for part, sqrt_factor in ((coefficient.a, Exact.const(1)), (coefficient.b, Exact.const(sp.sqrt(2)))):
            for exponent, number in part.t.items():
                rat, log = self.gaussian(exponent[:4], marked)
                rest = Exact(Poly({(0, 0, 0, 0) + exponent[4:]: number})) * sqrt_factor
                rational, logarithm = rational + rest * rat, logarithm + rest * log
        return rational, logarithm

    def integrate_divergence(self, coefficient, marked):
        answer = Exact()
        for part, sqrt_factor in ((coefficient.a, Exact.const(1)), (coefficient.b, Exact.const(sp.sqrt(2)))):
            for exponent, number in part.t.items():
                if exponent[:4] not in self.divergent_cache:
                    self.divergent_cache[exponent[:4]] = {
                        m: Exact.const(value) for m, value in IN.divergent_parts(exponent[:4]).items()}
                rest = Exact(Poly({(0, 0, 0, 0) + exponent[4:]: number})) * sqrt_factor
                answer = answer + rest * self.divergent_cache[exponent[:4]][marked]
        return answer


def show(md, polynomial):
    return [{"fields": md.describe(m), "coefficient": str(c)} for m, c in polynomial.items() if c]


def main():
    md = TriangleModes()
    S = md.S
    data = {kind: MC.free.data(kind) for kind, _ in MC.BLOCKS}
    edges = {e: MC.edge_space(md, e) for e in (1, 2, 3)}
    internal = [sign + "k" + str(e) for sign in ("", "-") for e in (1, 2, 3)]
    projected = {g: {g: Exact.const(1)} for g in range(S.n)}
    columns, zeros = md.lifted(data, "Pi", internal)
    projected.update(columns)
    projected.update({g: {} for g in zeros})
    project = S.automorphism(projected)
    DG = {key: {e: S.derivation(md.lifted(data, key, [f"k{e}", f"-k{e}"])[0], 1)
                for e in (1, 2, 3)} for key in ("G0", "GH")}
    vector = data["vector"]
    ghost_column = next(j for j in range(8) if vector["iota0"][9, j] != 0)
    assert vector["pi"][ghost_column, 9] == 1
    assert all(vector["pi"][ghost_column, j] == 0 for j in range(24) if j not in (6, 7, 9))
    external = {g: {g: Exact.const(1)} for g in range(S.n)}
    for mode in ("p1", "p2"):
        base = md.idx[mode] * MC.NP
        row = vector["pi"][ghost_column, :].subs(dict(zip(MC.free.Q, md.momS[mode])), simultaneous=True)
        for j, global_j in enumerate(MC.BLOCKS[0][1]):
            external[base + global_j] = {base + 9: Exact.const(row[j])} if row[j] != 0 else {}
    project_external = S.automorphism(external)
    O = md.operator()
    assert not S.derivation(md.lifted(data, "M", ["k1", "-k3"])[0], 1)(O)
    assert not S.sub(O, project(O)), "The Konishi source is not its own free cohomological projection"
    # Fix the regulator/Wick sign directly, including an odd spectator.
    Qedge = S.derivation(md.lifted(data, "M", ["k1", "-k1"])[0], 1)
    Delta = lambda polynomial: S.scale(-1, edges[1].laplacian(1)(polynomial))
    contract = lambda polynomial: MC.physical_propagator(md, edges[1], DG["G0"][1], polynomial)
    q_squared = sum((Exact.var(i) * Exact.var(i) for i in range(4)), Exact())
    interval_checks = 0
    for i, j, source in itertools.product(MC.BLOCKS[1][1], MC.BLOCKS[1][1], (False, True)):
        polynomial = S.mul({(md.idx["k1"] * MC.NP + i,): Exact.const(1)},
                           {(md.idx["-k1"] * MC.NP + j,): Exact.const(1)})
        if source:
            polynomial = S.mul({(md.eta,): Exact.const(1)}, polynomial)
        residual = S.sub(S.sub(Qedge(contract(polynomial)), contract(Qedge(polynomial))),
                         S.scale(q_squared, Delta(polynomial)))
        assert not residual, "Physical interval identity sign failed"
        interval_checks += 1
    total = {(side, marked): {} for side in ("physical", "holomorphic") for marked in (1, 2, 3)}
    wick_checks = {}
    for a, b, c, d in itertools.product(range(2), repeat=4):
        md.colour.update({"k1": (a, b), "-k1": (b, a), "k3": (a, b), "-k3": (b, a),
                          "k2": (c, d), "-k2": (d, c), "p1": (0, 1), "-p1": (1, 0),
                          "p2": (1, 0), "-p2": (0, 1)})
        I1, I2 = md.vertex(["-k1", "k2", "p1"]), md.vertex(["-k2", "k3", "p2"])
        for side, key in (("physical", "G0"), ("holomorphic", "GH")):
            op, left, right = (O, I1, I2) if side == "physical" else (project(O), project(I1), project(I2))
            parts = triangle(md, edges, DG[key], op, left, right)
            if side not in wick_checks and any(parts.values()):
                assert S.parity(op) == S.parity(left) == S.parity(right) == 0
                two_vertices = S.scale(Exact.const(sp.Rational(1, 2)),
                                       S.add(S.mul(left, right), S.mul(right, left)))
                assert not S.sub(two_vertices, S.mul(left, right))
                product = S.mul(op, two_vertices)
                checked = 0
                for marked in (1, 2, 3):
                    first, second = [e for e in (1, 2, 3) if e != marked]
                    Pfirst = lambda value: MC.physical_propagator(md, edges[first], DG[key][first], value)
                    Psecond = lambda value: MC.physical_propagator(md, edges[second], DG[key][second], value)
                    # The 1/2! from exp(hbar partial_P) is cancelled by the
                    # two orders of the distinct unmarked edge operators.
                    propagators = S.scale(Exact.const(sp.Rational(1, 2)),
                                          S.add(Pfirst(Psecond(product)), Psecond(Pfirst(product))))
                    full_wick = S.scale(-1, edges[marked].laplacian(1)(propagators))
                    assert not S.sub(full_wick, parts[marked]), "Triangle source/symmetry factor differs from the full Wick expansion"
                    checked += 1
                wick_checks[side] = {"two_vertex_factorial_cancelled_exactly": True,
                                     "direct_full_Wick_vs_triangle_checks": checked,
                                     "colour_assignment": [a, b, c, d]}
            for marked, polynomial in parts.items():
                assert all(all(g == md.eta or md.modes[g // MC.NP] in ("p1", "p2") for g in mono)
                           for mono in polynomial)
                total[side, marked] = S.add(total[side, marked], polynomial)
        print("colour assignment", (a, b, c, d), flush=True)
    table = IntegralTable()
    result = {"source": "eta bar_phi_I (psi_+^I+i sqrt(2) bar_F^{ddagger I})",
              "source_parity": "eta odd, source insertion eta O even",
              "source_free_closed_exactly": True,
              "source_equals_its_free_cohomological_projection": True,
              "source_Wick_weight_checks": wick_checks,
              "physical_interval_identity_including_odd_source_checks": interval_checks,
              "external_ghost_projection_derived_from_manuscript_free_matrix": True,
              "coefficient_field": "Q(i,sqrt(2)) with twelve independent momentum components and g",
              "internal_colour_assignments": 16,
              "external_colours": "E_01,E_10; tr_ad(ad E_01 ad E_10)=4; tr_R(t(E_01)t(E_10))=-4",
              "scope": "two-background c/bar_lambda channel, cubic triangle, W=Wbar=0",
              "proper_time_convention": "marked exp(-epsilon k^2)-1; other lines integrated epsilon to L",
              "loop_measure": "d^4q/(2pi)^4; displayed integrated values in units 1/(16pi^2)",
              "Wick_weight": "The two distinct external-momentum assignments cancel 1/2! from I^2; both source-leg assignments and all three marked edges are included.",
              "numerators": {}, "integrated": {}, "projected": {}}
    integrated = {}
    for side in ("physical", "holomorphic"):
        rats, logs, powers = {}, {}, {}
        for marked in (1, 2, 3):
            result["numerators"][f"{side}, marked {marked}"] = show(md, total[side, marked])
            for monomial, coefficient in total[side, marked].items():
                rat, log = table.integrate(coefficient, marked)
                rats[monomial] = rats.get(monomial, Exact()) + rat
                logs[monomial] = logs.get(monomial, Exact()) + log
                powers[monomial] = powers.get(monomial, Exact()) + table.integrate_divergence(coefficient, marked)
        rats, logs = S.clean(rats), S.clean(logs)
        integrated[side] = (rats, logs)
        result["integrated"][side] = {"rational": show(md, rats), "log(3/2)": show(md, logs),
                                      "1/epsilon": show(md, S.clean(powers))}
        assert not S.clean(powers)
        result["projected"][side] = {"rational": show(md, project_external(rats)),
                                      "log(3/2)": show(md, project_external(logs))}
        print(side, json.dumps(result["integrated"][side], indent=2), flush=True)
        print(side, "projected", result["projected"][side], flush=True)
    result["projected_physical_minus_holomorphic"] = {
        "rational": show(md, S.sub(project_external(integrated["physical"][0]), project_external(integrated["holomorphic"][0]))),
        "log(3/2)": show(md, S.sub(project_external(integrated["physical"][1]), project_external(integrated["holomorphic"][1])))}
    # Extract the physical coefficient and its Q-exact primitive directly.
    # In this reference t(E)=i ad(E), so tr_R(t(E01)t(E10))=-4.
    trace_tt = -MC.reference_colour_factors()["closed_matter_quadratic_component"]
    eta = {(md.eta,): Exact.const(1)}
    raw_form, lambda_form, primitive = {}, {}, {}
    for first, second in (("p1", "p2"), ("p2", "p1")):
        cf = {(md.idx[first] * MC.NP + 9,): Exact.const(1)}
        for da, db in itertools.product(range(2), repeat=2):
            coefficient = trace_tt * MC.EPS[da, db]
            if coefficient == 0:
                continue
            lfirst = {(md.idx[first] * MC.NP + 6 + da,): Exact.const(1)}
            lsecond = {(md.idx[second] * MC.NP + 6 + db,): Exact.const(1)}
            derivative = sum((Exact.const(sp.I * MC.SIG[mu][0, da]) * Exact.const(md.mom[first][mu])
                              for mu in range(4)), Exact())
            vector_plus = {}
            for mu in range(4):
                if MC.SIG[mu][0, da] != 0:
                    vector_plus[(md.idx[first] * MC.NP + mu,)] = Exact.const(MC.SIG[mu][0, da])
            raw_form = S.add(raw_form, S.scale(Exact.const(coefficient) * derivative, S.mul(eta, S.mul(cf, lsecond))))
            lambda_form = S.add(lambda_form, S.scale(Exact.const(coefficient), S.mul(eta, S.mul(lfirst, lsecond))))
            primitive = S.add(primitive, S.scale(Exact.const(coefficient), S.mul(eta, S.mul(vector_plus, lsecond))))
    raw_defect = integrated["physical"][0]
    monomial = next(iter(raw_defect))
    alpha = sp.cancel(-raw_defect[monomial].sym() / (raw_form[monomial].sym() * BASE[12] ** 2))
    assert not alpha.free_symbols
    assert not S.add(raw_defect, S.scale(Exact.const(alpha) * MC.GAUGE * MC.GAUGE, raw_form))
    Qexternal = S.derivation(md.lifted(data, "M", ["p1", "p2"])[0], 1)
    assert not S.sub(Qexternal(primitive), S.add(S.scale(-1, raw_form), S.scale(2, lambda_form)))
    cohomology_residual = S.sub(S.add(raw_defect, S.scale(Exact.const(2 * alpha) * MC.GAUGE * MC.GAUGE, lambda_form)),
                                S.scale(Exact.const(alpha) * MC.GAUGE * MC.GAUGE, Qexternal(primitive)))
    assert not cohomology_residual
    # Split the fixed-twist free differential by ordinary ghost number.
    # D0 raises ordinary ghost number by one; D1=delta preserves it.
    field_ghost = [0] * MC.NF
    field_ghost[9], field_ghost[10] = 1, -1
    ghost = field_ghost + [-1 - value for value in field_ghost]
    for kind, indices in MC.BLOCKS:
        matrix = data[kind]["M"]
        brst = sp.zeros(matrix.rows)
        susy = sp.zeros(matrix.rows)
        for i in range(matrix.rows):
            for j in range(matrix.cols):
                if matrix[i, j] == 0:
                    continue
                degree = ghost[indices[i]] - ghost[indices[j]]
                assert degree in (0, 1)
                (brst if degree == 1 else susy)[i, j] = matrix[i, j]
        data[kind]["D0"], data[kind]["D1"] = brst, susy
    D0 = S.derivation(md.lifted(data, "D0", ["p1", "p2"])[0], 1)
    D1 = S.derivation(md.lifted(data, "D1", ["p1", "p2"])[0], 1)
    assert not S.add(D0(primitive), raw_form)  # eta is odd
    assert not S.sub(D1(primitive), S.scale(2, lambda_form))
    assert not S.sub(S.sub(raw_defect, S.scale(Exact.const(alpha) * MC.GAUGE * MC.GAUGE, Qexternal(primitive))),
                    S.scale(-Exact.const(2 * alpha) * MC.GAUGE * MC.GAUGE, lambda_form))
    result["physical_coefficient"] = {
        "total_BV_two_background_coefficient_multiplying_g2_over_16pi2_tr_partial_c_lambda": str(alpha),
        "Noether_contribution_after_BRST_correction_multiplying_g2_over_16pi2_tr_lambda_lambda": str(2 * alpha),
        "raw_tensor_identity_exact": True,
        "Q_exact_primitive_identity_exact": True,
        "primitive": "(Q_BV+delta) tr_R(V_{+dot a} bar_lambda^{dot a}) = tr_R((partial_{+dot a}c)bar_lambda^{dot a}) - 2 tr_R(bar_lambda_{dot a}bar_lambda^{dot a})",
        "odd_source_sign": "defect(eta O) = -eta s1(O), where s1 is the total fixed-twist BV coefficient",
        "ordinary_ghost_degree_split_exact": True,
        "D0_on_primitive_without_eta": "D0 tr_R(V_{+dot a} bar_lambda^{dot a}) = tr_R((partial_{+dot a}c)bar_lambda^{dot a})",
        "D1_on_primitive_without_eta": "D1 tr_R(V_{+dot a} bar_lambda^{dot a}) = -2 tr_R(bar_lambda_{dot a}bar_lambda^{dot a})",
        "BRST_representative_correction": "O -> O - hbar i sqrt(2) g^2/(32 pi^2) tr_R(V_{+dot a}bar_lambda^{dot a}); this cancels the computed ordinary-ghost-one defect and induces the displayed Noether contribution, subject to completing the full source descent.",
        "rigid_ghost_before_specialization": "bar_phi_I (psi_+^I+i sqrt(2) epsilon bar_F^{ddagger I}), with epsilon:(dimension,J_L,ghost,R)=(-1/2,1/2,1,1)",
        "homogeneous_source_and_correction_charges": "Each source term and tr_R(V_{+dot a}bar_lambda^{dot a}) has (dimension,J_L,ghost,R)=(5/2,1/2,0,-1) and odd parity.",
        "scope": "two-background coefficient; the non-Abelian three-background box completion is not computed here"}
    result["channel_completeness_and_limits"] = {
        "quartic_source_graph": "The off-shell quartic vertices V^4 and V^2 bar_phi phi have no external c or bar_lambda endpoint; they cannot contribute to the checked two-background channel.",
        "marked_bridge_graph": "The (2,3,1) topology is a source-matter bubble attached by a gauge bridge to a pure-gauge cubic. Its complete colour factor is C^A_BC tr_R(t_A) = tr_R([t_B,t_C])/i = 0, for every marked placement before integration.",
        "one_loop_topologies": "With a bivalent matter singlet source, two cubic vertices and two gauge backgrounds, a connected one-loop graph is a triangle or a (2,3,1) bubble-with-bridge. A self-loop at the trivalent internal vertex would leave a matter-to-gauge edge incident at the source and is forbidden by representation type. A source-plus-quartic graph is excluded separately.",
        "classical_source": "At W=Wbar=0 the gauge-invariant completed bilinear is classically closed; its free projected representative equals itself, so no contact tree can attach to either source leg.",
        "finite_source_renormalization": "With classical source normalization fixed, a one-loop local source change shifts the total-BV answer by the classical BV differential of that source counterterm; the corresponding total-BV cohomology coefficient is unchanged.",
        "not_computed": "The three-background non-Abelian box completion, full source BRST descent, and insertions of independently chosen finite bulk quantum counterterms are not calculated. No whole raw Noether or fixed-prescription quantum differential is claimed.",
        "colour_extension": "The singlet source and two gauge insertions have the unique tensor tr_R(t_A t_B). The complete adjoint reference has its nonzero value -4; cyclicity identifies the reverse orientation."}
    result["gaussian_monomials_integrated"] = [list(alpha) for alpha in table.cache]
    output = ROOT / "stage23/manuscript_konishi.json"
    output.write_text(json.dumps(result, indent=2) + "\n")
    assert not result["projected_physical_minus_holomorphic"]["rational"]
    assert not result["projected_physical_minus_holomorphic"]["log(3/2)"]


if __name__ == "__main__":
    main()
