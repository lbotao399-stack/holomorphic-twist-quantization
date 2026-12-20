"""Free d-dimensional invariance before restriction to the external plane."""

from collections import defaultdict
from fractions import Fraction as Q
from majorana import vertices, MM, B


def sum_terms(terms):
    out = defaultdict(Q)
    count = 0
    for t in terms:
        assert len(t.slots) == 2 and all(MM.species(u) == "P" for u in t.slots)
        assert t.power == 1
        (fermion,) = [j for j, u in enumerate(t.slots) if u.f == "L"]
        kind = t.slots[1 - fermion].f
        assert kind in ("F", "Sb")
        ((a, b, seq),) = t.bilinears
        assert (a, b) in [("c", fermion), (fermion, "c")]
        # Incoming fermion momentum is p, the scalar has momentum -p.
        sign = (-1) ** (
            sum(i != fermion for i in t.mom_slots)
            + sum(i != fermion for i, x in t.hat_mom)
        )
        if b == "c":
            sign *= (-1) ** len(seq)
        assert len(seq) <= 2 and all(
            sum(z == v for _, z in t.hat_mom) == 1 for v in seq
        )
        if len(seq) == 2:
            sign *= B.S_CLIFF
        if not seq and t.hat_mom:
            assert len(t.hat_mom) == 2 and t.hat_mom[0][1] == t.hat_mom[1][1]
        else:
            assert len(seq) == len(t.hat_mom)
        for (idx, *mom), num, im in t.entries:
            assert len(mom) == len(t.mom_slots)
            key = kind, idx, tuple(sorted(mom)), len(t.hat_mom), im
            out[key] += sign * Q(num, 1 << t.shift)
            count += 1
    return count, len(out), {k: v for k, v in out.items() if v}


if __name__ == "__main__":
    terms = vertices(True)["DS2"].terms
    count, n, bad = sum_terms(terms)
    assert not bad, bad
    print(
        "quadratic variations",
        len(terms),
        "entries",
        count,
        "independent coefficients",
        n,
    )
    for name in ("RP_hat", "RFb_hat", "Rphi"):
        nbad = len(sum_terms([t for t in terms if ":" + name + "]" not in t.name])[2])
        print("without", name, "nonzero coefficients", nbad)
        assert nbad
