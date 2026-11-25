"""Exact one-loop transport along both entire affine gauge segments.

This extends Stage 19 from values at five gauges to a polynomial identity on
the whole path.  Each marked triangle has exactly two ordinary propagators;
the Laplacian, vertices, insertion and marked kernel are independent of the
path parameter.  Its degree in that parameter is therefore at most two.
Values at 0, 1/2 and 1 determine the polynomial exactly over Q(i).

The calculation uses the existing Stage 12 engine conventions without a
field/coupling rescaling.  It is a certificate for that engine, not an
independent identification of its interaction with the manuscript action.
The latter is addressed separately by manuscript_cubic.py in this directory.

All integrations use the exact rational/logarithmic formulas in integrals.py.
No numerical quadrature or floating-point tolerance enters any assertion.
"""

from pathlib import Path
import itertools
import json
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage19"))
import gauge_path_classes as GP

E = GP.entries
Poly = E.Poly
Fr = E.Fr
PATH = ("G0", "Gleg1", "Gmid", "Gleg2", "Gsplit")
SEGMENTS = (("G0", "Gleg1", "Gmid"), ("Gmid", "Gleg2", "Gsplit"))


def combine(parts):
    """Linear combination of external superpolynomials, with exact scalars."""
    out = {}
    for weight, value in parts:
        for mono, coeff in value.items():
            coeff = coeff if isinstance(coeff, Poly) else Poly.const(coeff)
            out[mono] = out.get(mono, Poly()) + weight * coeff
    return {mono: coeff for mono, coeff in out.items() if coeff}


def coefficients(values):
    """Return the coefficients of 1, t, t^2, given values at 0, 1/2, 1."""
    left, middle, right = values
    return (
        left,
        combine(((4, middle), (-3, left), (-1, right))),
        combine(((2, left), (-4, middle), (2, right))),
    )


def separate(value):
    return tuple({m: pair[k] for m, pair in value.items() if pair[k]}
                 for k in (0, 1))


def encode(su, value, *, slots=False):
    """Exact, readable sparse coefficients; generator indices fix ordering."""
    return [
        {"generators": list(mono), "fields": su.word(mono, slots=slots),
         "coefficient": str((cf if isinstance(cf, Poly) else Poly.const(cf)).sym())}
        for mono, cf in sorted(value.items())
    ]


def project_to_letters(su, value):
    return {m: c for m, cf in su.Rext(value).items()
            if (c := E.to_cone(cf if isinstance(cf, Poly) else Poly.const(cf)))}


def raw_at_gauge(su, pair, gauge, original):
    """Use precisely the Stage 12 Wick routine, changing only its propagator."""
    selected = {e: original[e] if gauge == "G0" else su.DG[(gauge, e)]
                for e in (1, 2, 3)}
    try:
        for e in (1, 2, 3):
            su.DG[("G0", e)] = selected[e]
        value, sizes, degree = su.local(*pair, "phys", False)
        divergent = su.divergent(su.last_numerators)
        return (*separate(value), divergent), sizes, degree
    finally:
        for e in (1, 2, 3):
            su.DG[("G0", e)] = original[e]


def check_classes(report):
    su = E.get_setup(True)
    GP.add_path_gauges(su)
    rows = {}
    for pair in itertools.product(E.LETTERS, repeat=2):
        hol = separate(su.local(*pair, "hol", True)[0])
        values = {g: separate(GP.triangle_class(su, *pair, g)) for g in PATH}
        checks = []
        for segment in SEGMENTS:
            channels = [coefficients([values[g][k] for g in segment]) for k in (0, 1)]
            equal = all(not combine(((1, channels[k][0]), (-1, hol[k])))
                        and not channels[k][1] and not channels[k][2]
                        for k in (0, 1))
            assert equal, (pair, segment, "nonconstant or unequal class")
            checks.append({
                "segment": [segment[0], segment[2]],
                "constant coefficient equals the direct holomorphic result": equal,
                "coefficient of t is zero, rational and logarithmic":
                    [not channels[k][1] for k in (0, 1)],
                "coefficient of t^2 is zero, rational and logarithmic":
                    [not channels[k][2] for k in (0, 1)],
            })
        rows[",".join(pair)] = {
            "holomorphic rational coefficient": encode(su, hol[0], slots=True),
            "holomorphic log(3/2) coefficient": encode(su, hol[1], slots=True),
            "whole-segment identities": checks,
        }
        print("class", pair, "both entire segments: PASS", flush=True)
    report["all 16 ordered letter pairs"] = rows
    report["all 16 classes agree for every point of both gauge segments"] = True


def check_raw(report, pair=("b", "b")):
    su = E.get_setup(False)
    GP.add_path_gauges(su)
    S = su.S
    Q = S.derivation(su.md.lifted(su.ds, "M_tw", ["p1", "p2"])[0], 1)
    P1, P2 = su.proj("p1"), su.proj("p2")
    h1, h2 = su.Dh("p1"), su.Dh("p2")

    def H2(value):
        return S.scale(Fr(1, 2), S.add(h1(value), h2(value),
                                      P1(h2(value)), h1(P2(value)))) if value else {}

    original = {e: su.DG[("G0", e)] for e in (1, 2, 3)}
    values, statistics = {}, {}
    for gauge in PATH:
        start = time.monotonic()
        values[gauge], sizes, degree = raw_at_gauge(su, pair, gauge, original)
        statistics[gauge] = {
            "component counts (rational, log(3/2), 1/epsilon)":
                [len(v) for v in values[gauge]],
            "maximum loop-momentum numerator degree": degree,
            "Wick intermediate sizes": sizes,
        }
        print("raw", pair, gauge, statistics[gauge]["component counts (rational, log(3/2), 1/epsilon)"],
              "elapsed", round(time.monotonic() - start, 2), flush=True)

    hol_su = E.get_setup(True)
    hol = separate(hol_su.local(*pair, "hol", True)[0])
    rows = []
    channel_names = ("rational", "log(3/2)", "1/epsilon")
    for segment in SEGMENTS:
        channels = [coefficients([values[g][k] for g in segment]) for k in range(3)]
        entry = {"segment": [segment[0], segment[2]], "coefficients": {}}
        for k, channel_name in enumerate(channel_names):
            output = []
            for power, value in enumerate(channels[k]):
                primitive, projected = H2(value), P1(P2(value))
                ward = not Q(value)
                reconstruction = not S.sub(S.add(Q(primitive), projected), value)
                expected = hol[k] if k < 2 and power == 0 else {}
                same_class = not combine(((1, project_to_letters(su, value)), (-1, expected)))
                assert ward, (segment, channel_name, power, "Ward residual")
                assert reconstruction, (segment, channel_name, power, "homotopy residual")
                assert same_class, (segment, channel_name, power, "class residual")
                output.append({
                    "power of the affine parameter": power,
                    "raw coefficient": encode(su, value),
                    "Pi_1 Pi_2 coefficient": encode(su, projected),
                    "H^(2) coefficient (exact primitive)": encode(su, primitive),
                    "Q_lin of coefficient is zero": ward,
                    "coefficient = Pi_1 Pi_2 coefficient + Q_lin H^(2) coefficient": reconstruction,
                    "zero-form, holomorphic-momentum class has the required value": same_class,
                })
            entry["coefficients"][channel_name] = output
        rows.append(entry)
    report["raw " + ",".join(pair)] = {
        "scope": "Full engine field/antifield output, eight unrestricted external momentum components; ordered colour-stripped triangle channel.",
        "five exact evaluations": statistics,
        "whole-segment coefficient certificates": rows,
        "raw coefficients are constant along the whole path":
            all(not coefficients([values[g][k] for g in segment])[p]
                for segment in SEGMENTS for k in range(3) for p in (1, 2)),
    }


def main():
    started = time.monotonic()
    report = {
        "arithmetic": "Gaussian rationals and formal log(3/2), exactly; no numerical integration",
        "normalization": "Unchanged Stage 12 engine normalization; local amplitudes carry its common 1/(16 pi^2).",
        "polynomial degree proof": "Two ordinary propagators, each affine in the path parameter, and one parameter-independent marked heat kernel; all vertices, external maps, Laplacian and integration prescriptions are fixed. Thus the complete local and power-divergent answers have degree at most two on each segment.",
        "coefficient reconstruction": ["f(0)", "4 f(1/2) - 3 f(0) - f(1)", "2 f(0) - 4 f(1/2) + 2 f(1)"],
        "scope limitation": "The engine interaction is inherited from Stage 12; the independent original-action certificate is manuscript_cubic.py. This calculation does not establish all colour channels or arbitrary higher-point insertions.",
    }
    check_classes(report)
    output = HERE / "standard_gauge_q1_path.json"
    output.write_text(json.dumps(report, indent=2) + "\n")
    check_raw(report)
    report["elapsed seconds (not used in any check)"] = round(time.monotonic() - started, 2)
    output.write_text(json.dumps(report, indent=2) + "\n")
    print("PASS: whole-path classes and raw bb Ward/homotopy certificates", flush=True)


if __name__ == "__main__":
    main()
