#!/usr/bin/env python3
"""Compare the independently computed primitive with the ordinary Ward sum."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json

import sympy as S

HERE = Path(__file__).resolve().parent
module = SourceFileLoader("exact_matrix_element", str(
    HERE / "combine-open-derivative-g5-gluino-pair-and-previous-linear.py")).load_module()
transfer = SourceFileLoader("source_transfer", str(
    HERE / "check-open-derivative-g5-transfer-master-labels.py")).load_module()


def main():
    parser = ArgumentParser()
    for key in ("ward", "poles", "marked", "out"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    payload = {key: getattr(args, key).read_bytes() for key in ("ward", "poles", "marked")}
    ward, poles, marked = (json.loads(payload[key]) for key in ("ward", "poles", "marked"))
    ordinary_pole = S.sympify(ward["literal_pole"])
    assert ordinary_pole == S.sympify(poles["ordinary_ward_pole"])
    hat = S.sympify(ward["literal_explicit_hat_finite"])
    exact = ward["signed_exact_mu2_1_including_hat"]
    merged, _ = module.decode(exact)
    regular = -S.sympify(exact["signed_rational_with_explicit_hat"]) / 4
    primitive = S.sympify(marked["literal"])
    assert primitive == -sum(S.sympify(row["finite"]) for row in marked["ordered_rows"].values()) / 4
    assert len(marked["ordered_rows"]) == 157
    scalar = {}
    for name in ("box", "triangle", "bubble_log"):
        scalar[name] = {key: str(-S.sympify(value) / 4)
                        for key, value in exact[name+"_coefficients"].items()
                        if S.sympify(value) != 0}
    assert all(S.isprime(int(key)) for key in scalar["bubble_log"])
    census = transfer.census(transfer.PRIMARY)["scalar_labels"]
    for kind, n in (("box", 4), ("triangle", 3)):
        assert not (scalar[kind].keys() & set(census[n]["true_only"]))
    basis_zero = not any(scalar.values())
    assert basis_zero == (S.expand(-merged / 4 - regular) == 0)
    complete = (poles["ordinary_gauge_outgoing_status"] == "measured_full"
                and all(f"bulk5_{channel}_{slot}" in ward["included"]
                        for slot in (1, 3, 4) for channel in ("euler", "rigid")))
    strict_pole = poles.get("literal_strict_barred_counterterm_pole")
    if complete:
        assert strict_pole is not None
        assert S.sympify(strict_pole) + ordinary_pole == 0
        assert S.sympify(poles["literal_strict_barred_MSbar_constant_coefficient"]) == S.sympify(strict_pole)
    output = {
        "scope": "Original fixed SU(2) relative derivative probe, literal g^5/(4 pi)^2",
        "current_catalogued_ordinary_packets_assembled": complete,
        "physical_ward_completeness_proven": False,
        "literal_ordinary_pole": str(ordinary_pole),
        "literal_strict_barred_counterterm_pole": strict_pole,
        "literal_ordinary_exact_rational_piece_including_hat": str(regular),
        "literal_ordinary_explicit_hat": str(hat),
        "literal_ordinary_exact_barred_rational_piece": str(S.expand(regular - hat)),
        "residual_master_counts": {key: len(value) for key, value in scalar.items()},
        "literal_residual_master_coefficients": scalar,
        "basis_zero_coefficient_by_coefficient": basis_zero,
        "literal_separately_computed_primitive": str(primitive),
        "unit_scale_literal_ordinary_minus_primitive": str(S.expand(regular - primitive))
                                                        if complete and basis_zero else None,
        "source_sha256": {key: sha256(value).hexdigest() for key, value in payload.items()},
        "qualification": "This is a coefficient-by-coefficient test in the implemented scalar basis. "
                         "Assembling this catalogue does not prove that no Ward partners were omitted. A nonzero residual does not establish master independence. "
                         "At unit scale the strict barred pole subtracts no finite term after removal of "
                         "the common MSbar constant. Other finite source conventions are not fixed here.",
    }
    args.out.write_text(json.dumps(output, indent=2) + "\n")
    print({key: value for key, value in output.items() if key not in
           ("literal_residual_master_coefficients", "source_sha256", "qualification")})


if __name__ == "__main__":
    main()
