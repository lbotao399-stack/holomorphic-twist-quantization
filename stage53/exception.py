"""Order two on O_7, lifted in two orders before taking the quotient."""

from collections import Counter
from pathlib import Path
import json
import sys
from paired import (
    J,
    fans,
    pages,
    source,
    substitute,
    expand,
    keep,
    filtration,
    s,
    contract,
    projected,
)
from quotient import basis, derivation


def first_order(k):
    initial = source(k, 3)
    assert source(k, 1) == pages.lift(k)
    print("input Taylor terms", len(initial), flush=True)
    image = fans.linear(1, initial)
    print("order one before the quotient", len(image), flush=True)
    A = substitute(image, expand, 2)
    assert keep(A, 0) == pages.pull(fans.linear(1, pages.lift(k)))
    assert not s(A, 2)
    print(
        "order one by doublet degree",
        sorted(Counter(map(filtration, A)).items()),
        flush=True,
    )
    raw = pages.pull(fans.linear(2, pages.lift(k)))
    print("projected two-loop on the original", len(raw), flush=True)
    assert J.add(projected(A), derivation(raw)) == {}
    print(
        "projected order-two square zero, terms on each side",
        len(derivation(raw)),
        flush=True,
    )
    return A, raw


def lift(A, rows):
    rem, primitive, rank = pages.eliminate(keep(A, 0), rows)
    assert not rem and rank == 64
    for order in range(3):
        if order:
            residual = J.add(A, J.neg(s(primitive, order)))
            primitive = J.add(primitive, contract(residual, order))
        assert s(primitive, order) == keep(A, order)
        print("lift through I degree", order, "terms", len(primitive), flush=True)
    return primitive


def obstruction(k=7):
    assert k == 7
    A, raw = first_order(k)
    rows = list(pages.basis(k, 3))
    for degree in (2, 3):
        assert set(basis(k, degree, 0)) == set(pages.basis(k, degree))
    incoming = pages.eliminate({}, pages.basis(k, 2))[2]
    outgoing = pages.eliminate({}, rows)[2]
    assert len(rows) == incoming + outgoing
    assert not list(basis(9, 2, -8))
    print(
        "degree three",
        len(rows),
        "incoming",
        incoming,
        "outgoing",
        outgoing,
        flush=True,
    )
    P = lift(A, rows)
    V = lift(A, reversed(rows))
    assert P != V
    answers = []
    for primitive in (P, V):
        projected_lift = projected(primitive)
        print("projected one-loop on the correction", len(projected_lift), flush=True)
        ans = J.add(raw, J.neg(projected_lift))
        assert not derivation(ans) and not pages.hd(ans)
        print("closed order-two vector", len(ans), flush=True)
        answers.append(ans)
    for order in range(2):
        partial = J.add(raw, J.neg(projected(keep(P, order))))
        print(
            "truncation after I degree",
            order,
            "closure defect",
            len(derivation(partial)),
            "missing terms",
            len(J.add(answers[0], J.neg(partial))),
            flush=True,
        )
    diff = J.add(answers[0], J.neg(answers[1]))
    print("terms in difference of lifted obstructions", len(diff), flush=True)
    return dict(z=answers[0], alternate=answers[1], primitive=P, second=V)


if __name__ == "__main__":
    obj = obstruction()
    if len(sys.argv) > 1:
        data = {
            name: [[m, str(w)] for m, w in sorted(v.items())] for name, v in obj.items()
        }
        Path(sys.argv[1]).write_text(json.dumps(data, separators=(",", ":")) + "\n")
