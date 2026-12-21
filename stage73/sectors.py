"""Test the remaining physical pure-vector outputs with odd fermion number."""

from collections import Counter
from integrand import Constant, Full, SM, cycle, loop, plans, route


def check(fields):
    order = len(fields)
    ext = tuple((f, i, "CDEG"[i]) for i, f in enumerate(fields))
    counts = Counter()
    for root, seq, rest, part in plans("ff", 0, order):
        for terms, legs, assign in cycle.diagrams(
            [root, *seq], fields, rest, SM.can_line
        ):
            counts["wick"] += 1
            rt = route(terms, legs, assign, order)
            # LLLV with one derivative has degree zero in external momenta.
            basis = Constant if order == 4 else Full
            for ck, sig, r, h, e, d, z, tr in loop.raw(
                terms, legs, assign, None, counts, routed=rt, externals=ext, basis=basis
            ):
                if h <= 1:
                    counts["eligible"] += len(tr)
    print("".join(fields), counts["wick"], counts["branches"], counts["eligible"], flush=True)
    assert counts["wick"] and not counts["eligible"]


def main():
    for fields in (("L",), ("L", "L", "L"), ("L", "L", "L", "V")):
        check(fields)


if __name__ == "__main__":
    main()
