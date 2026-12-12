"""Enumerate exterior physical jet types of the integrated BMHV one-loop defect."""
from collections import defaultdict

# Name, twice canonical dimension, ordinary ghost number,
# and largest twice left Cartan weight (all lower weights differ by 2).
SPECIES = (
    ("derivative", 2, 0, 1), ("vector", 2, 0, 1),
    ("left gluino", 3, 0, 1), ("right gluino", 3, 0, 0),
    ("auxiliary", 4, 0, 0), ("antighost", 4, -1, 0),
    ("vector antifield", 6, -1, 1), ("left gluino antifield", 5, -1, 1),
    ("right gluino antifield", 5, -1, 0), ("auxiliary antifield", 4, -1, 0),
    ("ghost antifield", 8, -2, 0), ("antighost antifield", 4, 0, 0),
)

def by_monomial(degree):
    """Enumerate multisets. The dimension-zero ghost count is forced."""
    dimension = 8 + degree
    ans = set()

    def visit(coeffs, d, gh, spin):
        if len(coeffs) == len(SPECIES):
            count_c = 1 - degree - gh
            if d == 0 and count_c >= 0 and spin >= degree and (spin-degree) % 2 == 0:
                ans.add((count_c, *coeffs))
            return
        _, dim, ghost, weight = SPECIES[len(coeffs)]
        for m in range(d // dim + 1):
            visit(coeffs+(m,), d-m*dim, gh+m*ghost, spin+m*weight)

    visit((), dimension, 0, 0)
    return ans

def by_labeled_weights(degree):
    """Independent generating-function enumeration with both doublet weights."""
    limit = 8 + degree
    states = {(0, 0, 0): {()}}
    for _, dim, ghost, weight in SPECIES:
        new = defaultdict(set)
        for (d, gh, w), words in states.items():
            for multiplicity in range((limit-d)//dim + 1):
                for spin in range(-weight*multiplicity, weight*multiplicity+1, 2):
                    new[d+dim*multiplicity, gh+ghost*multiplicity, w+spin].update(
                        word+(multiplicity,) for word in words)
        states = new
    return {(1-degree-gh, *word)
            for (d, gh, w), words in states.items()
            if d == limit and w == -degree and 1-degree-gh >= 0
            for word in words}

def classify(degree, packet):
    p = dict(zip(("ghost", *(row[0] for row in SPECIES)), packet))
    get = p.__getitem__
    left, right = get("left gluino"), get("right gluino")
    if degree == 1:
        if not left+right:
            return "cubic defect requires exterior gluino"
        if get("antighost antifield"):
            return "one-leg antighost antifield"
        if get("auxiliary") or get("auxiliary antifield"):
            return "auxiliary decoupling"
        if get("ghost"):
            assert get("vector antifield") + get("antighost") == 1
            return "ghost segment requires four extra cubic vertices"
        return "direct field check"
    assert degree == 2
    if get("ghost"):
        assert get("left gluino antifield") == 2
        return "antisymmetric adjoint trace"
    if get("antighost") or get("auxiliary antifield"):
        return "direct auxiliary or antighost check"
    assert get("left gluino antifield") + get("right gluino antifield") == 1
    return "direct gluino antifield check"

def display(packet):
    return " + ".join(f"{n} {s}" for (s, n) in
                      zip(("ghost", *(r[0] for r in SPECIES)), packet) if n)

for degree, count in [(1, 22), (2, 7), (3, 0), (4, 0)]:
    packets = by_monomial(degree)
    assert packets == by_labeled_weights(degree)
    assert len(packets) == count
    print(f"rigid degree {degree}: {count}")
    for packet in sorted(packets):
        print(f"  {display(packet)}: {classify(degree, packet)}")
# Each unit of negative ghost number has twice dimension >= 4;
# adding any ordinary ghost only makes the bound stricter.
assert all(dim >= -4*gh for _, dim, gh, _ in SPECIES)
# 4(n-1) > 8+n for n >= 5, and the gap is increasing.
assert 4*(5-1) > 8+5 and 4 > 1
