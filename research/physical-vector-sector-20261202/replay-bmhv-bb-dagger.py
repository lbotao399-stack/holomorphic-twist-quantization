"""Exact Cartan-weight census and auxiliary-antifield path checks."""
from itertools import product

# Dimensions and Spin(4) Cartan weights are doubled.
# The tuple is (name, dimension, ghost number, parity, left, right).
fields = [
    ("c", 0, 1, 1, 0, 0), ("c*", 8, -2, 0, 0, 0),
    ("D", 4, 0, 0, 0, 0), ("D*", 4, -1, 1, 0, 0),
]
for name, dim, gh, parity in [("L", 3, 0, 1), ("L*", 5, -1, 0)]:
    fields += [(name, dim, gh, parity, a, b)
               for a, b in [(1, 0), (-1, 0), (0, 1), (0, -1)]]
for name, dim, gh, parity in [("V", 2, 0, 0), ("W", 6, -1, 1), ("d", 2, 0, 0)]:
    fields += [(name, dim, gh, parity, a, b)
               for a, b in product((-1, 1), repeat=2)]

def enumerate_weights(r):
    result = {}
    def visit(i, budget, gh, parity, left, right, slots):
        if i == len(fields):
            if (budget, gh, parity % 2, left, right) == (0, 1-r, 1, 4-r, 0):
                key = " ".join(sorted(slots))
                result[key] = result.get(key, 0) + 1
            return
        name, d, g, p, l, q = fields[i]
        # Zero-cost c only appears once in this list. All slots of
        # negative ghost number cost >= 2 (four doubled units) per unit.
        cap = budget // d if d else 1 + (8+r)//4
        for n in range(cap+1):
            visit(i+1, budget-n*d, gh+n*g, parity+n*p,
                  left+n*l, right+n*q, slots + [name]*n)
    visit(0, 8+r, 0, 0, 0, 0, [])
    return result

expected = [
    {"V V V V c", "V V V c d", "V V c d d", "V c d d d", "c d d d d"},
    {"L V V V", "L V V d", "L V d d", "L d d d", "L L L",
     "L* V V c", "L* V c d", "L* c d d"},
    {"D* L L", "L L* V", "L L* d", "L* L* c"},
    {"D* D* L", "D* L* V", "D* L* d", "L* W", "L c*"},
    {"D* D* D*", "D* c*"},
]
for r, total in enumerate([9, 17, 10, 8, 2]):
    got = enumerate_weights(r)
    assert set(got) == expected[r], (r, got)
    assert sum(got.values()) == total
    print(f"rigid degree {r}: {total} Cartan-component patterns")

# Check the hat word on the mark-side open path, and on both types
# of bulk direct paths after the barred-barred defect is removed.
def projection_test(prefix, endpoint_is_hat, fixed_barred_vertices):
    tail = ["M"] if endpoint_is_hat else []
    for slash_is_hat in (False, True):
        n_barred = fixed_barred_vertices + int(not endpoint_is_hat) + int(not slash_is_hat)
        if n_barred % 2:
            continue
        word = prefix + (["K"] if slash_is_hat else []) + tail
        while any(a == b == "K" for a,b in zip(word, word[1:])):
            i = next(i for i in range(len(word)-1) if word[i:i+2] == ["K","K"])
            word = word[:i] + word[i+2:]
        assert len(word) == 1, word

for hat in (False, True):
    projection_test(["K"], hat, 0)  # each of the three marked boxes
    projection_test([], hat, 1)     # cubic bulk Fierz defect
projection_test([], True, 1)       # hatted quadratic bulk defect
print("same-chirality hat-rank filters passed")
