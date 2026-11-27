#!/usr/bin/env python3
"""Stage 24: which local one-loop redefinitions can change which part of Q_1 (on the BPS letters).

A redefinition O -> O + hbar psi'(O) (operator mixing, field or coupling renormalization, change of normal ordering
of products, change of gauge) changes   Q_1 -> Q_1 + [Q_0, psi'] .
On the letters (free cohomology) Q_0 has no free part and raises the number of letters by exactly one.  Hence the
component of [Q_0, psi'] that maps k letters to m letters comes from the component of psi' mapping k letters to
m - 1 letters.  In particular the 2 -> 2 two-site density of Q_1 can only move through psi' that LOWERS the letter
number (2 -> 1, and 3 -> 2 acting after Q_0).

Constraints on psi' (all hold for any local counterterm of a massless theory with dimensionless couplings, in any
gauge and any scheme):
  * canonical dimension Delta, Lorentz j3, flavour F (couplings y, ybar as spurions F = -3, +3), statistics;
    the twisted Z-grading and U(1)_R are NOT used (they can be anomalous);
  * locality: on plane waves psi'(X1(q1)...Xk(qk)) has a POLYNOMIAL kernel in the q's, so the number of derivatives
    can only go down, by deg K = Delta_out(base) - Delta_in(base) >= 0;
  * dotted SU(2) covariance: the kernel is a polynomial in eps(q_i, q_j) (even degree).
Letters (base charges, Delta and j3 of a derivative D_{+a}: 1 and 1/2):
  c (1/2, -1/2, 0, odd)   [D_{+a} c = 2 lambdabar_a]
  phibar (1, 0, -1, even), Psi (3/2, 1/2, +1, odd), f (2, 1, 0, even).
Since Delta and 2 j3 change by the same amount per derivative, Delta - 2 j3 is derivative independent and must be
conserved; the derivative count then fixes deg K.
Writes stage24/redef_freedom.json
"""
import itertools, json
from fractions import Fraction as Fr
from pathlib import Path

L = {"c": (Fr(1, 2), Fr(-1, 2), 0, 1), "g": (Fr(1), Fr(0), -1, 0), "be": (Fr(3, 2), Fr(1, 2), 1, 1), "b": (Fr(2), Fr(1), 0, 0)}
NAME = {"c": "c", "g": "phibar", "be": "Psi", "b": "f"}


def charges(word):
    D = sum(L[x][0] for x in word); j = sum(L[x][1] for x in word)
    F = sum(L[x][2] for x in word); p = sum(L[x][3] for x in word) % 2
    return D, j, F, p


def allowed(win, wout):
    """(ok, degK, flavour compensation) for a local, covariant, symmetric map win -> wout (letter types only)"""
    Di, ji, Fi, pi = charges(win)
    Do, jo, Fo, po = charges(wout)
    if Di - 2 * ji != Do - 2 * jo or pi != po:
        return None
    degK = Do - Di                      # = number of derivatives removed
    if degK < 0 or degK.denominator != 1 or degK % 2:
        return None
    dF = Fi - Fo                        # compensated by couplings: y^a ybar^b with 3(b - a) = -dF
    if dF % 3:
        return None
    return int(degK), dF


def main():
    out = {"letters": {NAME[k]: {"Delta": str(v[0]), "j3": str(v[1]), "F": v[2], "parity": v[3]} for k, v in L.items()},
           "letter-lowering maps": {}, "letter-preserving maps (examples)": {}}
    total_lowering = 0
    for k in (2, 3, 4):
        for m in range(1, k):
            found = []
            for win in itertools.product(L, repeat=k):
                for wout in itertools.product(L, repeat=m):
                    a = allowed(win, wout)
                    if a:
                        found.append({"in": [NAME[x] for x in win], "out": [NAME[x] for x in wout],
                                      "derivatives removed": a[0], "flavour carried by couplings": a[1]})
            out["letter-lowering maps"][f"{k}->{m}"] = found
            total_lowering += len(found)
    ex = []
    for win in itertools.product(L, repeat=2):
        for wout in itertools.product(L, repeat=2):
            a = allowed(win, wout)
            if a:
                ex.append(f"{NAME[win[0]]} {NAME[win[1]]} -> {NAME[wout[0]]} {NAME[wout[1]]} (removes {a[0]}, dF {a[1]})")
    out["letter-preserving maps (examples)"]["2->2"] = ex
    one = [f"{NAME[a]} -> {NAME[b]}" for a in L for b in L if allowed((a,), (b,))]
    out["letter-preserving maps (examples)"]["1->1"] = one
    out["number of letter-lowering maps (k <= 4)"] = total_lowering
    out["conclusion"] = ("no local, covariant, symmetric map lowers the number of letters, so [Q_0, psi'] has no 2->2 "
                         "component: the two-site density of Q_1 is invariant" if total_lowering == 0 else
                         "letter-lowering maps exist; their effect on the 2->2 density must be computed")
    json.dump(out, open(Path(__file__).resolve().parent / "redef_freedom.json", "w"), indent=1)
    print("letter-lowering maps:", {k: len(v) for k, v in out["letter-lowering maps"].items()})
    print("1->1:", one)
    print("2->2 examples:", len(ex), ex[:8])
    print(out["conclusion"])


if __name__ == "__main__":
    main()
