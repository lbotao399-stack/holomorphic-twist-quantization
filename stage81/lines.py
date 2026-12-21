"""Physical matrices, standard dressing and the split tail on linear functions."""

import sys
from pathlib import Path

import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage23"))
from manuscript_free import Q, data, source  # noqa: E402


def exact(matrix):
    return matrix.applyfunc(s.expand)


def rev(matrix):
    return matrix.xreplace({q: -q for q in Q})


def zero(matrix):
    assert exact(matrix).is_zero_matrix, list(exact(matrix).todok().items())[:3]


def components(kind):
    table = data(kind)
    total = table["M"]
    n = total.cols
    k = s.zeros(n)
    for j in range(n // 2):
        k[j, j + n // 2] = k[j + n // 2, j] = (-1) ** (1 + table["par"][j])
    raw = source.matrices(source.model(kind))[0]
    free = exact(raw.subs({source.xi1: 0, source.xi2: 0}))
    return table, free, total - free, k


def check():
    q2 = sum(k * k for k in Q)
    for kind in ("chiral", "vector"):
        d, free, susy, k = components(kind)
        total, gauge, proj, h = d["M"], d["G0"], d["Pi"], d["h"]
        n = free.cols
        signs = s.diag(*[(-1) ** p for p in d["par"]])
        shift = exact(susy * gauge)
        line = -gauge.T * k
        zero(susy * susy)
        zero(susy * gauge + gauge * susy)
        zero(shift * shift)
        zero(susy * shift)
        zero(shift * susy)
        zero(free * shift - shift * free + q2 * susy)
        zero(shift.T * k + k * rev(shift))
        zero(shift.T * line)
        zero(line * rev(shift))
        zero(line[n // 2 :, :])
        zero(line[:, n // 2 :])
        # The unflattened Paper III ghost has the opposite sign.
        fields = [(-1 if name == "c" else 1) for name in d["names"][: n // 2]]
        change = s.diag(*fields, *[-value for value in fields])
        zero(change.T * k * change + k)
        zero(change * shift * change + shift)
        if kind == "chiral":
            assert shift[15, 1] == s.expand(s.sqrt(2) * s.I * q2)
        else:
            assert shift[16, 8] == -q2

        ac = s.eye(n) - proj
        tail = exact(-h.T * k)
        hol = exact(-d["GH"].T * k)
        zero(proj.T * k - k * rev(proj))
        zero(proj.T * tail)
        zero(tail * rev(proj))
        zero(ac.T * hol)
        zero(hol * rev(ac))
        zero(tail.T - signs * rev(tail))
        zero(total.T * tail + signs * tail * rev(total) + ac.T * k)
        zero(total.T * hol + signs * hol * rev(total) + q2 * proj.T * k)
        zero(-(d["GH"] + q2 * h).T * k - hol - q2 * tail)
        if kind == "chiral":
            zero(proj[:, 3])
            assert tail[3, 7] == -s.Rational(1, 3)
            assert tail[3, 9] == s.I * s.sqrt(2) / 3
            zero(tail[4:7, :])
            zero(hol[3:8, 3:8])
        print(
            kind,
            f"{n} coordinates, {len(shift.todok())} shear, "
            f"{len(tail.todok())} contact, {len(hol.todok())} retained entries",
        )
        print("  shear / pairing / both heat commutators / tail factorization: zero")


if __name__ == "__main__":
    check()
