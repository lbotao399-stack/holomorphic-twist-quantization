"""Bulk rigid breaking in the component fixing the matter current counterterm."""

from collections import Counter, defaultdict
from fractions import Fraction
from wz import vertices, SM, B, cycle, loop, sp


def sequences():
    V = vertices()
    (W,) = [v for v in V["verts"] if v.name == "W_P"]
    g = B.Vertex(
        "G", [t for v in V["verts"] if v.order == 1 and v != W for t in v.terms], 1
    )
    dW = B.Vertex("dW", [t for t in V["DS3"].terms if t.name.startswith("s[W")], 1)
    dG = B.Vertex("dG", [t for t in V["DS3"].terms if not t.name.startswith("s[W")], 1)
    for v, others in ((V["DS2"], [W, W]), (dW, [W])):
        for j in range(1 + len(others)):
            yield [v] + others[:j] + [g] + others[j:]
    yield [dG, W, W]


def calc():
    fields = ("SbP", "L", "FP")
    ext = [(f, j, "ABC"[j]) for j, f in enumerate(fields)]
    stats = Counter()
    acc = defaultdict(Fraction)
    for seq in sequences():
        for terms, legs, assign in cycle.diagrams(seq, fields, 0, SM.can_line):
            stats["wick"] += 1
            for ck, p, e, (axes, mom, im), v in cycle.amplitudes(
                terms, legs, assign, ext, False, stats, loop.branches
            ):
                assert not mom and not e
                stats["components"] += 1
                acc[ck, p, axes, im] += v
    out = defaultdict(int)
    for (ck, p, axes, im), v in acc.items():
        out[ck, p, axes] += sp.S(-2) ** p * sp.I**im * v
    print("bulk", dict(stats))
    ans = {i: v for i, v in out.items() if v}
    ck = (
        (("Y", "C", "x0", "x1"), ("Yb", "A", "x0", "x2"), ("r", "P", "B", "x1", "x2")),
        (),
    )
    assert ans == {(ck, 1, (0, 1, 0)): sp.I}, ans
    # Q(lambda_- psi_+) contains -i sqrt(2) lambda_- F.
    shift = ans[ck, 1, (0, 1, 0)] / (sp.I * sp.sqrt(2))
    assert shift == sp.sqrt(2) / 2
    print("breaking", ans)
    print("finite action coefficient", shift)


if __name__ == "__main__":
    calc()
