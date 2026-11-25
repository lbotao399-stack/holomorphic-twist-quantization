"""Stage 18: two checks behind the case analysis of contact_cases.py.
 (a) the type lemma (T) is not an artefact of names: count the vertex terms with 0, 1, 2, 3 legs of contact type;
 (b) the projector Pi is symmetric for the BV pairing, so that the heat kernel splits as K = K_coh + K_ac with
     K_ac = ((1-Pi) x (1-Pi)) K:  w(Pi_q x, y) = w(x, Pi_{-q} y) for all coordinates x at q, y at -q.
"""
import sys, os, json, itertools
HERE18 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE18, "..", "stage17"))
from fan_original import *
from setup3 import wv
import sympy as sp
OUTDIR = os.path.dirname(os.path.abspath(__file__))

if __name__ == "__main__":
    log = {}
    cp, ok = solve_couplings()
    ds = {"vector": split_data("vector"), "chiral": split_data("chiral")}
    ctypes = set(json.load(open(os.path.join(OUTDIR, "contact_types.json")))["contact types"])
    p, k = MOM[0], MOM[1]
    m3 = neg4(add4(p, k))
    col = {p: (1, 2), k: (2, 3), m3: (3, 1)}
    col.update({neg4(q): (j, i) for q, (i, j) in list(col.items())})
    md = NumModes(col, NP, PARP, NFP)
    S = md.S
    md.active = [p, k, m3] + [neg4(q) for q in (p, k, m3)]
    dat = build(md)
    V = gauge_fix(S, total_cubic(S, dat, cp, Fr(1), Fr(1)), dat["Psi"])
    want = sorted(md.idx[q] for q in (p, k, m3))
    V = {mono: cf for mono, cf in V.items() if sorted(g // NP for g in mono) == want}
    hist = {}
    for mono in V:
        n_ = sum(1 for g in mono if ALLNAMES[g % NP] in ctypes)
        hist[n_] = hist.get(n_, 0) + 1
    log["(a) vertex terms by number of contact-type legs"] = hist
    # (b) symmetry of Pi for the pairing, per block: the pairing pairs field j at q with antifield j at -q (sign by parity)
    res = {}
    for name in ("vector", "chiral"):
        d = ds[name]
        n2 = d["pip"].shape[1]
        half = n2 // 2
        Pq = sp.simplify((d["iotap"] * d["pip"]).subs(wv(MOM[0]), simultaneous=True))
        Pm = sp.simplify((d["iotap"] * d["pip"]).subs(wv(neg4(MOM[0])), simultaneous=True))
        # pairing matrix J: J[a, b] = <e_a(q), e_b(-q)>, field a with antifield a+half
        par = [PARP[i] for i in dict(BLOCKS)[name]]
        J = sp.zeros(n2, n2)
        for a in range(half):
            J[a, a + half] = 1
            J[a + half, a] = -1 if par[a] % 2 == 0 else 1
        lhs = sp.simplify(Pq.T * J)        # w(Pi x, y)
        rhs = sp.simplify(J * Pm)          # w(x, Pi y)
        res[name] = {"w(Pi x, y) = w(x, Pi y)": lhs == rhs,
                     "w(Pi x, y) = -w(x, Pi y)": lhs == -rhs}
    log["(b) symmetry of Pi for the BV pairing (as matrices; sign conventions of the pairing tried both ways)"] = res
    for k_, v in log.items():
        print(k_, ":", v)
    json.dump(log, open(os.path.join(OUTDIR, "pairing_checks.json"), "w"), indent=1, default=str)
