#!/usr/bin/env python3
"""Direct cubic certificate in the displayed manuscript field conventions.

Inputs are (L-vec), (L-mat), (L-pot), (L-bv-xi), sigma-def, and Psi_xi.
xi=(0,1), all spinor indices stay in the manuscript order (+,-), and no
coefficient is solved from the CME.  The adjoint colour realization uses
rho(V)X=[V,X], hence t(V)X=i[V,X], exactly as rho_A=-i t_A specifies.

The default uses the original paper's covariant derivatives and antichiral
Yukawa ordering.  --connection literal and --antichiral-yukawa pre-fix retain
the two monograph transcription errors as negative controls, without changing
a field or coupling normalization.  Every choice is recorded in the output.

Commands:
  python stage23/manuscript_cubic.py
  python stage23/manuscript_cubic.py --colour-bubbles
  python stage23/manuscript_cubic.py --connection literal --antichiral-yukawa pre-fix --no-bubbles

The first gate independently compares the quadratic colour-polynomial action
with the Stage22 literal manuscript free differential.  All cubic and marked
bubble checks then keep eight independent momentum components symbolic over
Q(i,sqrt(2)).  The gauge and two superpotential couplings remain independent
formal variables.  Residuals are saved before the final assertion.
"""
import argparse
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
from manuscript_exact import Exact, Poly, BASE, matrix_at, arithmetic_checks
import manuscript_free as free
sys.path.insert(0, str(ROOT / "stage4"))
from color import CF, comm, trace, Space
from sym import bracket, gauge_fix

NF, NP = 20, 40
FIELD_NAMES = ["V0", "V1", "V2", "V3", "lambda_+", "lambda_-",
               "bar_lambda_dot+", "bar_lambda_dot-", "D", "c", "cprime", "Bprime",
               "phi", "psi_+", "psi_-", "F", "bar_phi", "bar_psi_dot+",
               "bar_psi_dot-", "bar_F"]
NAMES = FIELD_NAMES + [name + "^ddagger" for name in FIELD_NAMES]
FIELD_PARITY = [0, 0, 0, 0, 1, 1, 1, 1, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0]
PARITY = FIELD_PARITY + [1 - p for p in FIELD_PARITY]
BLOCKS = [("vector", list(range(12)) + list(range(20, 32))),
          ("chiral", list(range(12, 20)) + list(range(32, 40)))]
SIG, SIGB = free.source.SIG, free.source.SIGB
EPS = free.source.EPS_UP
XI = sp.Matrix([0, 1])
XI_LOWER = free.source.EPS_DOWN * XI
I, SQRT2 = Exact.const(sp.I), Exact.const(sp.sqrt(2))
GAUGE, W, WBAR = Exact.var(8), Exact.var(9), Exact.var(10)


class Modes:
    def __init__(self):
        self.modes = ["k1", "k2", "p1", "-k1", "-k2", "-p1"]
        self.idx = {m: j for j, m in enumerate(self.modes)}
        q, p = tuple(Poly.var(i) for i in range(4)), tuple(Poly.var(4 + i) for i in range(4))
        qS, pS = tuple(BASE[:4]), tuple(BASE[4:8])
        self.mom = {"k1": q, "k2": tuple(a - b for a, b in zip(q, p)), "p1": p}
        self.momS = {"k1": qS, "k2": tuple(a - b for a, b in zip(qS, pS)), "p1": pS}
        self.colour = {"k1": (1, 0), "k2": (2, 0), "p1": (1, 2)}
        self.negof = {}
        for m in self.modes[:3]:
            self.mom["-" + m] = tuple(-x for x in self.mom[m])
            self.momS["-" + m] = tuple(-x for x in self.momS[m])
            self.colour["-" + m] = self.colour[m][::-1]
            self.negof[m], self.negof["-" + m] = "-" + m, m
        pairs = [(self.idx[m] * NP + f, self.idx[self.negof[m]] * NP + NF + f)
                 for m in self.modes for f in range(NF)]
        self.S = Space(PARITY * len(self.modes), pairs)
        self.active = list(self.modes)

    def field(self, index):
        return CF([(Exact.const(1), (self.idx[m] * NP + index,), self.colour[m], self.mom[m])
                   for m in self.active], PARITY[index])

    def lifted(self, data, key, modes):
        columns, zeros = {}, set()
        for m in modes:
            base = self.idx[m] * NP
            substitutions = dict(zip(free.Q, self.momS[m]))
            for kind, indices in BLOCKS:
                block = matrix_at(data[kind][key], substitutions)
                for j in range(len(indices)):
                    if block[j]:
                        columns[base + indices[j]] = {base + indices[i]: c for i, c in block[j].items()}
                    else:
                        zeros.add(base + indices[j])
        return columns, zeros

    def describe(self, monomial):
        return [NAMES[g % NP] + "(" + self.modes[g // NP] + ")" for g in monomial]


def build(md, connection="covariant", antichiral_yukawa="source"):
    """Literal ordered products, with all numerical coefficients supplied."""
    S, f = md.S, md.field
    tr = lambda x: trace(S, x)
    V, Vs = [f(mu) for mu in range(4)], [f(NF + mu) for mu in range(4)]
    lam, lams = [f(4 + a) for a in range(2)], [f(NF + 4 + a) for a in range(2)]
    lamb, lambs = [f(6 + a) for a in range(2)], [f(NF + 6 + a) for a in range(2)]
    D, Ds, c, cs, cp, B, cps = f(8), f(28), f(9), f(29), f(10), f(11), f(30)
    phi, phis, F, Fs = f(12), f(32), f(15), f(35)
    psi, psis = [f(13 + a) for a in range(2)], [f(33 + a) for a in range(2)]
    phib, phibs, Fb, Fbs = f(16), f(36), f(19), f(39)
    psib, psibs = [f(17 + a) for a in range(2)], [f(37 + a) for a in range(2)]
    f0 = [[V[nu].d(mu) - V[mu].d(nu) for nu in range(4)] for mu in range(4)]
    connection_sign = -1 if connection == "literal" else 1
    out = {key: {} for key in ("free", "pure_gauge", "gauge_matter", "W", "Wbar")}

    def add(key, coefficient, expression):
        coefficient = Exact.const(coefficient)
        if coefficient:
            out[key] = S.add(out[key], tr(coefficient * expression))

    # L_vec and its free gauge/SUSY variations; antifields are on the right,
    # exactly as in (L-bv-xi), including the odd-field ordering signs.
    for mu in range(4):
        for nu in range(4):
            add("free", sp.Rational(-1, 4), f0[mu][nu] * f0[mu][nu])
            add("pure_gauge", -GAUGE * Exact.const(sp.Rational(1, 2)),
                f0[mu][nu] * comm(V[mu], V[nu]))
        for da in range(2):
            for a in range(2):
                add("free", I * Exact.const(SIGB[mu][da, a]), lamb[da] * lam[a].d(mu))
                add("pure_gauge", I * GAUGE * Exact.const(SIGB[mu][da, a]),
                    lamb[da] * comm(V[mu], lam[a]))
        add("free", 1, c.d(mu) * Vs[mu])
        add("pure_gauge", GAUGE, comm(V[mu], c) * Vs[mu])
        for a, da, dc in itertools.product(range(2), repeat=3):
            add("free", -XI[a] * SIG[mu][a, da] * EPS[da, dc], lamb[dc] * Vs[mu])
            add("free", -I * Exact.const(XI[a] * SIG[mu][a, da] * EPS[da, dc]),
                lamb[dc].d(mu) * Ds)
            add("pure_gauge", -I * GAUGE * Exact.const(XI[a] * SIG[mu][a, da] * EPS[da, dc]),
                comm(V[mu], lamb[dc]) * Ds)
    add("free", sp.Rational(1, 2), D * D)
    add("free", 1, B * cps)
    for a in range(2):
        add("free", XI_LOWER[a], D * lams[a])
        add("pure_gauge", -GAUGE, comm(c, lam[a]) * lams[a])
        add("pure_gauge", -GAUGE, comm(c, lamb[a]) * lambs[a])
        for mu, nu, b in itertools.product(range(4), range(4), range(2)):
            sigma2 = (SIG[mu] * SIGB[nu] - SIG[nu] * SIGB[mu]) / 4
            coefficient = -I * Exact.const(sigma2[a, b] * XI_LOWER[b])
            add("free", coefficient, f0[mu][nu] * lams[a])
            add("pure_gauge", GAUGE * coefficient, comm(V[mu], V[nu]) * lams[a])
    add("pure_gauge", -GAUGE, comm(c, D) * Ds)
    add("pure_gauge", -GAUGE * Exact.const(sp.Rational(1, 2)), comm(c, c) * cs)

    # L_mat.  t=i rho translates the pre-fix +igVt connection to -g[V,.],
    # and the original paper's -igVt connection to +g[V,.].  The trace-dual
    # barred matrix has the same commutator sign as its unbarred partner.
    for mu in range(4):
        add("free", -1, phib.d(mu) * phi.d(mu))
        add("gauge_matter", -connection_sign * GAUGE, phib.d(mu) * comm(V[mu], phi))
        add("gauge_matter", -connection_sign * GAUGE, comm(V[mu], phib) * phi.d(mu))
        for da, a in itertools.product(range(2), repeat=2):
            add("free", I * Exact.const(SIGB[mu][da, a]), psib[da] * psi[a].d(mu))
            add("gauge_matter", connection_sign * I * GAUGE * Exact.const(SIGB[mu][da, a]),
                psib[da] * comm(V[mu], psi[a]))
        for b, da in itertools.product(range(2), repeat=2):
            coefficient = SQRT2 * Exact.const(SIG[mu][b, da] * XI[b])
            add("free", coefficient, phib.d(mu) * psibs[da])
            add("gauge_matter", connection_sign * GAUGE * coefficient,
                comm(V[mu], phib) * psibs[da])
            for dc in range(2):
                coefficient2 = -coefficient * Exact.const(EPS[da, dc])
                add("free", coefficient2, psib[dc].d(mu) * Fbs)
                add("gauge_matter", connection_sign * GAUGE * coefficient2,
                    comm(V[mu], psib[dc]) * Fbs)
    add("free", 1, Fb * F)
    for a in range(2):
        add("free", -I * SQRT2 * Exact.const(XI[a]), psi[a] * phis)
        add("free", -I * SQRT2 * Exact.const(XI_LOWER[a]), F * psis[a])
        for b in range(2):
            add("gauge_matter", -SQRT2 * GAUGE * Exact.const(EPS[a, b]),
                phib * comm(lam[a], psi[b]))
            # Source eq-B-12 gives +i sqrt(2) g bar_psi t bar_lambda phi.
            # With t=i rho this is -sqrt(2) g tr(bar_psi[bar_lambda,phi]).
            yukawa_sign = -1 if antichiral_yukawa == "source" else 1
            add("gauge_matter", yukawa_sign * SQRT2 * GAUGE * Exact.const(EPS[a, b]),
                psib[a] * comm(lamb[b], phi))
        add("gauge_matter", -2 * I * GAUGE * Exact.const(XI[a]),
            comm(lam[a], phib) * Fbs)
    add("gauge_matter", -I * GAUGE, phib * comm(D, phi))
    # The dual representation, identified by trace, gives the same adjoint
    # BRST expression -g[c,X] for barred and unbarred fields.
    for field, antifield in [(phi, phis), (F, Fs), (phib, phibs), (Fb, Fbs)] + list(zip(psi, psis)) + list(zip(psib, psibs)):
        add("gauge_matter", -GAUGE, comm(c, field) * antifield)

    # W=y tr(phi^3)/3 and Wbar=ybar tr(phib^3)/3, written via the Hessians
    # in (L-pot).  These are only benchmark invariant cubic tensors.
    add("W", W, F * (phi * phi))
    add("Wbar", WBAR, Fb * (phib * phib))
    for a, b in itertools.product(range(2), repeat=2):
        add("W", W * Exact.const(EPS[a, b]), phi * (psi[a] * psi[b]))
        add("Wbar", -WBAR * Exact.const(EPS[a, b]), phib * (psib[a] * psib[b]))
    gauge = I * D
    for mu in range(4):
        gauge = gauge + V[mu].d(mu)
    Psi = tr(cp * gauge)
    return {key: gauge_fix(S, polynomial, Psi) for key, polynomial in out.items()}


def vertices(md, modes, connection="covariant", antichiral_yukawa="source"):
    wanted = sorted(md.idx[m] for m in modes)
    return {key: {mono: coefficient for mono, coefficient in polynomial.items()
                  if sorted(g // NP for g in mono) == wanted}
            for key, polynomial in build(md, connection, antichiral_yukawa).items() if key != "free"}


def edge_space(md, edge):
    selected = {md.idx[f"k{edge}"], md.idx[f"-k{edge}"]}
    return Space(md.S.par, [(f, a) for f, a in md.S.pairs if f // NP in selected])


def physical_heat(md, edge, left, right):
    # The physical antibracket is the negative of the legacy algebra bracket.
    sign = 1 if md.S.parity(left) else -1
    return md.S.scale(sign, bracket(edge, left, right))


def physical_propagator(md, edge, derivation, polynomial):
    # partial_(hK)=-1/2 [h*,Delta_phys]_+, Delta_phys=-Delta_legacy.
    Delta = edge.laplacian(1)
    return md.S.scale(Exact.const(sp.Rational(1, 2)),
                      md.S.add(derivation(Delta(polynomial)), Delta(derivation(polynomial))))


def reference_colour_factors():
    """Nonzero components of the unique cubic and quadratic colour tensors."""
    def unit(n, a, b):
        value = sp.zeros(n)
        value[a, b] = 1
        return value

    X, Y, Z = unit(3, 0, 1), unit(3, 2, 0), unit(3, 1, 2)
    antisymmetric = sp.trace(X * (Y * Z - Z * Y))
    symmetric = sp.trace(X * (Y * Z + Z * Y))
    assert antisymmetric == -1 and symmetric == 1
    basis = [unit(2, a, b) for a, b in itertools.product(range(2), repeat=2)]

    def ad(A):
        return sp.Matrix.hstack(*[sp.Matrix(list(A * E - E * A)) for E in basis])

    adjoint_trace = sp.trace(ad(basis[1]) * ad(basis[2]))
    variables = sp.symbols("x00 x01 x10 x11")
    matrix = sp.Matrix(2, 2, variables)
    casimir = sum((E * (E.T * matrix - matrix * E.T)
                   - (E.T * matrix - matrix * E.T) * E for E in basis), sp.zeros(2))
    assert casimir == 4 * matrix - 2 * sp.trace(matrix) * sp.eye(2)
    open_factor = sp.trace(basis[2] * casimir.subs(dict(zip(variables, list(basis[1])))))
    assert adjoint_trace == open_factor == 4
    return {"cubic_Lie_bracket_and_representation_component": int(antisymmetric),
            "cubic_symmetric_superpotential_component": int(symmetric),
            "pure_gauge_quadratic_component": int(adjoint_trace),
            "closed_matter_quadratic_component": int(adjoint_trace),
            "open_matter_quadratic_component": int(open_factor),
            "matrix_casimir_identity_exact": True}


def run(connection="covariant", colour_bubbles=False, bubbles=True, antichiral_yukawa="source"):
    result = {"action_convention": "literal manuscript coordinates, xi=(0,1), antifields on the right",
              "matter_connection": connection,
              "antichiral_yukawa_ordering": antichiral_yukawa,
              "rho_convention": "rho_A=-i t_A, rho(V)X=[V,X] in the adjoint reference",
              "coefficient_field": "Q(i,sqrt(2)); sqrt(2)^2=2 exactly",
              "arithmetic_checks": arithmetic_checks(),
              "reference_colour_factors": reference_colour_factors(),
              "momenta": [str(x) for x in BASE[:8]],
              "couplings": {"c0": "g", "c1": "y", "c2": "ybar"},
              "fitted_coefficients": False,
              "numerical_momentum_substitutions": False,
              "checks": {}}
    md = Modes()
    S = md.S
    data = {kind: free.data(kind) for kind, _ in BLOCKS}
    result["free_checks"] = {kind: datum["checks"] for kind, datum in data.items()}
    result["minimal_A_columns"] = {kind: datum["A_columns"] for kind, datum in data.items()}
    representation_charge = [0] * NP
    for j in (12, 13, 14, 15, 36, 37, 38, 39):
        representation_charge[j] = 1
    for j in (16, 17, 18, 19, 32, 33, 34, 35):
        representation_charge[j] = -1
    type_checks = {}
    for kind, indices in BLOCKS:
        for key in ("M", "h", "Pi", "PiA", "PiB", "GH", "G0"):
            matrix = data[kind][key]
            type_checks[kind + ": " + key] = all(
                representation_charge[indices[i]] == representation_charge[indices[j]]
                for i in range(matrix.rows) for j in range(matrix.cols) if matrix[i, j] != 0)
    result["free_operators_preserve_R_and_dual_R"] = type_checks
    assert all(type_checks.values())
    print("Free manuscript matrices and quadratic field arithmetic passed", flush=True)

    def check(label, polynomial):
        polynomial = S.clean(polynomial)
        record = {"zero": not polynomial, "field_monomials": len(polynomial),
                  "coefficient_terms": sum(Exact.const(c).coefficient_terms for c in polynomial.values())}
        if polynomial:
            record["first_terms"] = [{"fields": md.describe(m), "coefficient": str(c)}
                                     for m, c in list(polynomial.items())[:8]]
            record["complete_residual"] = [{"fields": md.describe(m), "coefficient": str(c)}
                                          for m, c in polynomial.items()]
        result["checks"][label] = record
        print(label, {key: value for key, value in record.items() if key != "complete_residual"}, flush=True)
        return not polynomial

    # Independent audit of the builder's quadratic part and all 40 free
    # variations on +k1, including antifield and gauge-fermion signs.
    built = build(md, connection, antichiral_yukawa)
    matrix_columns, _ = md.lifted(data, "M", ["k1"])
    free_residual = {}
    for j in range(NP):
        g = md.idx["k1"] * NP + j
        actual = S.scale(-1, bracket(S, built["free"], {(g,): Exact.const(1)}))
        expected = {(i,): c for i, c in matrix_columns.get(g, {}).items()}
        residual = S.sub(actual, expected)
        if residual:
            free_residual[NAMES[j]] = [{"fields": md.describe(m), "coefficient": str(c)}
                                     for m, c in residual.items()]
    result["independent_quadratic_builder_matches_free_matrix"] = not free_residual
    result["quadratic_builder_residual"] = free_residual
    print("Independent quadratic builder matches:", not free_residual, flush=True)

    triple, opposite = ["-k1", "k2", "p1"], ["k1", "-k2", "-p1"]
    left = vertices(md, triple, connection, antichiral_yukawa)
    result["vertex_representation_types"] = {
        "pure_gauge": all(sorted(representation_charge[g % NP] for g in mono) == [0, 0, 0]
                          for mono in left["pure_gauge"]),
        "gauge_matter": all(sorted(representation_charge[g % NP] for g in mono) == [-1, 0, 1]
                            for mono in left["gauge_matter"]),
        "W": all(sorted(representation_charge[g % NP] for g in mono) == [1, 1, 1]
                 for mono in left["W"]),
        "Wbar": all(sorted(representation_charge[g % NP] for g in mono) == [-1, -1, -1]
                    for mono in left["Wbar"]),
    }
    assert all(result["vertex_representation_types"].values())
    differential = S.derivation(md.lifted(data, "M", triple)[0], 1)
    for sector, vertex in left.items():
        result[sector + "_vertex_monomials"] = len(vertex)
        check(sector + ": cubic CME", differential(vertex))
    if connection == "covariant" and antichiral_yukawa == "pre-fix":
        old_yukawa = {}
        for a, b in itertools.product(range(2), repeat=2):
            old_yukawa = S.add(old_yukawa, trace(S,
                (SQRT2 * GAUGE * Exact.const(EPS[a, b])) *
                (md.field(17 + a) * comm(md.field(6 + b), md.field(12)))))
        wanted = sorted(md.idx[m] for m in triple)
        old_yukawa = {m: c for m, c in old_yukawa.items()
                      if sorted(g // NP for g in m) == wanted}
        residual_difference = S.sub(differential(left["gauge_matter"]),
                                     S.scale(2, differential(old_yukawa)))
        result["remaining_residual_is_twice_old_yukawa_variation"] = not residual_difference
        assert not residual_difference

    projectors = {}

    def project(key, modes, polynomial):
        cache = key, tuple(modes)
        if cache not in projectors:
            U = {g: {g: Exact.const(1)} for g in range(S.n)}
            columns, zeros = md.lifted(data, key, modes)
            U.update(columns)
            U.update({g: {} for g in zeros})
            projectors[cache] = S.automorphism(U)
        return projectors[cache](polynomial)

    for sector in ("pure_gauge", "gauge_matter", "Wbar"):
        vertex = left[sector]
        hol = project("Pi", triple, vertex)
        result[sector + "_projected_monomials"] = len(hol)
        result[sector + "_one_B_controls"] = [len(project("PiB", [m], hol)) for m in triple]
        for i, mode in enumerate(triple):
            vb = project("PiB", [mode], vertex)
            others = [m for m in triple if m != mode]
            check(f"{sector}: B2 slot {i}", S.sub(vb, project("Pi", others, vb)))
        for i, j in itertools.combinations(range(3), 2):
            check(f"{sector}: B1 slots {i},{j}", project("PiB", [triple[i], triple[j]], hol))
        if sector == "Wbar":
            for i, mode in enumerate(triple):
                check(f"Wbar: no B slot {i}", project("PiB", [mode], hol))

    contact_types, contact_pairs = set(), set()
    for kind, indices in BLOCKS:
        h = data[kind]["h"]
        for j in range(h.cols):
            for i in range(h.rows):
                if h[i, j] == 0:
                    continue
                ci = indices[i] + NF if indices[i] < NF else indices[i] - NF
                pair = tuple(sorted((indices[j], ci)))
                contact_pairs.add(pair)
                contact_types.update(pair)
    result["contact_pairs"] = [[NAMES[i], NAMES[j]] for i, j in sorted(contact_pairs)]
    result["T_contact_leg_histograms"] = {}
    for sector, vertex in left.items():
        histogram = {i: 0 for i in range(4)}
        for mono in vertex:
            histogram[sum(g % NP in contact_types for g in mono)] += 1
        result["T_contact_leg_histograms"][sector] = histogram
    result["T_at_most_one_contact_leg"] = all(hist[2] == hist[3] == 0
                                             for hist in result["T_contact_leg_histograms"].values())
    print("T contact histograms", result["T_contact_leg_histograms"], flush=True)

    if bubbles:
        edges = {e: edge_space(md, e) for e in (1, 2)}
        derivations = {(e, key): S.derivation(md.lifted(data, key, [f"k{e}", f"-k{e}"])[0], 1)
                       for e in (1, 2) for key in ("h", "GH", "G0")}
        right = vertices(md, opposite, connection, antichiral_yukawa)
        vleft = S.add(*(left[k] for k in ("pure_gauge", "gauge_matter", "Wbar")))
        vright = S.add(*(right[k] for k in ("pure_gauge", "gauge_matter", "Wbar")))
        external = {md.idx["p1"], md.idx["-p1"]}
        result["standard_bubble_controls"] = {}
        for marked, other in ((1, 2), (2, 1)):
            heat = physical_heat(md, edges[marked], vleft, vright)
            for key in ("h", "GH", "G0"):
                out = physical_propagator(md, edges[other], derivations[other, key], heat)
                out = {m: c for m, c in out.items() if c and all(g // NP in external for g in m)}
                if key == "G0":
                    result["standard_bubble_controls"][str(marked)] = len(out)
                    print("standard bubble control", marked, len(out), flush=True)
                else:
                    check(f"marked {marked}: {key} bubble", out)
        if colour_bubbles:
            full_colour_bubbles(md, data, connection, antichiral_yukawa, edges, derivations, result, check)

    result["all_zero_identities_pass"] = all(r["zero"] for r in result["checks"].values())
    result["all_required_checks_pass"] = (result["all_zero_identities_pass"]
        and result["independent_quadratic_builder_matches_free_matrix"]
        and result["T_at_most_one_contact_leg"]
        and all(result[k + "_projected_monomials"] for k in ("pure_gauge", "gauge_matter", "Wbar"))
        and all(any(result[k + "_one_B_controls"]) for k in ("pure_gauge", "gauge_matter")))
    if bubbles:
        result["all_required_checks_pass"] &= all(result["standard_bubble_controls"].values())
    return result


def full_colour_bubbles(md, data, connection, antichiral_yukawa, edges, derivations, result, check):
    """All 16 internal trace-dual gl(2) assignments; three sectors separate."""
    S = md.S
    triple, opposite = ["-k1", "k2", "p1"], ["k1", "-k2", "-p1"]
    external = {md.idx["p1"], md.idx["-p1"]}
    vector = set(BLOCKS[0][1])
    totals = {(sector, marked, key): {} for sector in ("pure_gauge", "closed_matter", "open_matter")
              for marked in (1, 2) for key in ("h", "GH", "G0")}
    for a, b, c, d in itertools.product(range(2), repeat=4):
        md.colour.update({"k1": (a, b), "-k1": (b, a), "k2": (c, d), "-k2": (d, c),
                          "p1": (0, 1), "-p1": (1, 0)})
        left = vertices(md, triple, connection, antichiral_yukawa)
        right = vertices(md, opposite, connection, antichiral_yukawa)
        for sector in ("pure_gauge", "gauge_matter"):
            for marked, other in ((1, 2), (2, 1)):
                heat = physical_heat(md, edges[marked], left[sector], right[sector])
                for key in ("h", "GH", "G0"):
                    out = physical_propagator(md, edges[other], derivations[other, key], heat)
                    out = {m: coefficient for m, coefficient in out.items()
                           if coefficient and all(g // NP in external for g in m)}
                    if sector == "pure_gauge":
                        assert all(all(g % NP in vector for g in m) for m in out)
                        totals[sector, marked, key] = S.add(totals[sector, marked, key], out)
                    else:
                        closed, opened = {}, {}
                        for m, coefficient in out.items():
                            number = sum(g % NP in vector for g in m)
                            assert number in (0, 2)
                            (closed if number == 2 else opened)[m] = coefficient
                        totals["closed_matter", marked, key] = S.add(totals["closed_matter", marked, key], closed)
                        totals["open_matter", marked, key] = S.add(totals["open_matter", marked, key], opened)
        print("complete colour assignment", (a, b, c, d), flush=True)
    controls = {}
    for (sector, marked, key), polynomial in totals.items():
        label = f"complete colour: {sector}, marked {marked}, {key}"
        if key == "G0":
            controls[label] = len(polynomial)
        else:
            check(label, polynomial)
    result["complete_colour_standard_controls"] = controls
    result["complete_internal_colour_assignments"] = 16
    assert all(controls.values())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--connection", choices=("literal", "covariant"), default="covariant")
    parser.add_argument("--antichiral-yukawa", choices=("pre-fix", "source"), default="source")
    parser.add_argument("--no-bubbles", action="store_true")
    parser.add_argument("--colour-bubbles", action="store_true")
    parser.add_argument("--expect-matter-cme-residual", action="store_true",
                        help="Run a documented pre-fix negative control; require only its matter CME to fail.")
    args = parser.parse_args()
    result = run(args.connection, args.colour_bubbles, not args.no_bubbles, args.antichiral_yukawa)
    suffix = "_colour" if args.colour_bubbles else ""
    scenario = "source" if (args.connection, args.antichiral_yukawa) == ("covariant", "source") else args.connection + "_" + args.antichiral_yukawa.replace("-", "_")
    if args.expect_matter_cme_residual:
        result["expected_negative_control_pass"] = (
            result["independent_quadratic_builder_matches_free_matrix"]
            and not result["checks"]["gauge_matter: cubic CME"]["zero"]
            and all(record["zero"] for label, record in result["checks"].items()
                    if label != "gauge_matter: cubic CME"))
    output = ROOT / "stage23" / f"manuscript_cubic_{scenario}{suffix}.json"
    output.write_text(json.dumps(result, indent=2) + "\n")
    if args.expect_matter_cme_residual:
        assert result["expected_negative_control_pass"], "The documented negative control changed; inspect the exact JSON."
    else:
        assert result["all_required_checks_pass"], "A source-action identity has a residual; inspect the exact JSON."


if __name__ == "__main__":
    main()
