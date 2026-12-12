#!/usr/bin/env python3
"""Check same-route walks in the fixed-ray BMHV quadratic Hessian."""
from itertools import product
from fractions import Fraction
import json

# Pairs of dynamical endpoint species in the unshifted propagator.
# Powers are denominator and minimal numerator scaling at the soft point.
PROPAGATOR = {
    ("V", "V"): (2, 0),
    ("lambda", "lambda"): (2, 1),
    ("c", "c'"): (2, 0),
    ("c'", "c"): (2, 0),
    ("D", "D"): (0, 0),
}
# The shifted gauge fermion supplies c' * partial(lambda) and its
# reversed ordered Hessian entry, with one soft momentum in either.
MIXING = {("c'", "lambda"): 1, ("lambda", "c'"): 1}


def explicit_walks(count):
    rows = []
    for legs in product(PROPAGATOR, repeat=count + 1):
        turns = [(a[1], b[0]) for a, b in zip(legs, legs[1:])]
        if all(turn in MIXING for turn in turns):
            scaling = sum(n - d for d, n in (PROPAGATOR[x] for x in legs))
            scaling += sum(MIXING[t] for t in turns)
            rows.append((legs, scaling))
    return rows


def composition(count):
    state = dict(PROPAGATOR)
    # Store (denominator power, numerator power), not reduced degree.
    for _ in range(count):
        updated = {}
        for (first, end), (den, num) in state.items():
            for (enter, leave), shift in MIXING.items():
                for (left, right), (d, n) in PROPAGATOR.items():
                    if end == enter and leave == left:
                        key = first, right
                        assert key not in updated
                        updated[key] = den + d, num + shift + n
        state = updated
    return {pair: n - d for pair, (d, n) in state.items()}


def main():
    data = []
    for count in range(6):
        walks = explicit_walks(count)
        endpoint_degrees = {(legs[0][0], legs[-1][1]): deg for legs, deg in walks}
        assert len(endpoint_degrees) == len(walks)
        assert endpoint_degrees == composition(count)
        # Radial measure contributes d = 4 - 2 epsilon to the
        # homogeneous integral degree. Test Re epsilon = 1/4.
        margins = [Fraction(7, 2) + deg for _, deg in walks]
        assert all(m > 0 for m in margins)
        data.append({
            "number_of_mixing_vertices": count,
            "allowed_walks": [[list(map(list, legs)), deg] for legs, deg in walks],
            "minimum_radial_margin_at_epsilon_1_over_4":
                str(min(margins)) if margins else None,
        })
    assert [len(row["allowed_walks"]) for row in data] == [5, 2, 1, 0, 0, 0]
    assert [min(deg for _, deg in explicit_walks(i)) for i in range(3)] == [-2, -2, -3]
    # Dropping just one derivative from the two-insertion walk would
    # give degree -4 and invalidates the argument.
    degree = explicit_walks(2)[0][1]
    assert 4 + (degree - 1) == 0
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
