"""Control: the one-loop obstruction along eta on the elementary (lambda, A) two-point sector, dimensional reduction.

Ob^(1)(eta) = -LIM d/dD R_{Delta(eta)} with Delta(eta) = (4-D) N(eta) + (x-moment of the Fierz vertex):
the (4-D) N(eta) part gives R_N(4), the residue at D = 4 of the one-loop graphs with one N(eta) vertex and two
external legs (lambda, A).  If it vanishes, the restoring counterterm along eta can be taken zero and S_1 is given by
the two-body graphs alone (as used in s1_qs.py, where S_1 Q_0 K = 1/2 (xi,eta) D_1 K came out with the full D_1).
"""
import json
import numpy as np
import engine as E
from s1_qs import N2, N3

np.seterr(all="ignore")


def run():
    f, N = E.su2()
    nadj = 3
    eta = np.random.default_rng(11).normal(size=16)
    p = np.array([0.35, -0.6, 0.25, 0.45])
    emf = lambda ext: {ext[0]: p, ext[1]: -p}
    sets = [("N3,LLA", [N3(f, eta), E.V_LLA(f)], 1.0),
            ("N3,AAA", [N3(f, eta), E.V_AAA(f)], 1.0),
            ("N2,LLA,AAA", [N2(f, eta), E.V_LLA(f), E.V_AAA(f)], 1.0),
            ("N2,LLA,LLA", [N2(f, eta), E.V_LLA(f), E.V_LLA(f)], 0.5)]
    rep = {}
    total = 0
    for lab, terms, pref in sets:
        res = E.residue_ext(terms, ["A", "L"], emf, nroot=12)
        tot = 0
        for ext, v in res.items():
            kinds = [terms[e[0]].kinds[e[1]] for e in ext]
            if kinds == ["L", "A"]:
                v = np.transpose(v, (2, 3, 0, 1))
            tot = tot + v
        X = pref * np.einsum("cMcx->Mx", tot) / nadj / N
        rep[lab] = float(np.abs(X).max())
        total = total + X
    rep["total |R_N(4)| on (A_M, lambda) (max entry)"] = float(np.abs(total).max())
    rep["total scalar block max"] = float(np.abs(total[4:]).max())
    rep["total gauge block max"] = float(np.abs(total[:4]).max())
    return rep


if __name__ == "__main__":
    rep = run()
    print(json.dumps(rep, indent=1))
    json.dump(rep, open("out/ob_eta.json", "w"), indent=1)
